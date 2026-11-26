//! Building the `object_store` client for a remote URL, with each cloud's
//! standard credential and configuration discovery.
//!
//! `object_store::parse_url` configures a store from the URL alone: it reads
//! no environment, so S3 gets only EC2 instance-role credentials and the
//! us-east-1 region, GCS ignores `GOOGLE_APPLICATION_CREDENTIALS`, and Azure
//! gets only managed identity. Here:
//!
//! - S3 credentials and settings come from `aws-config`'s default chain, the
//!   same one botocore and the AWS CLI use (env, profiles, SSO, assume-role,
//!   `credential_process`, web identity, ECS/EKS, IMDS), and each bucket's
//!   region is looked up once, so inputs may span regions.
//! - GCS and Azure read their standard environment variables (for the Azure
//!   CLI's login, set `AZURE_USE_AZURE_CLI=true`).
//!
//! One store is built per bucket (or container) and reused for the rest of
//! the process.

use crate::runtime;
use anyhow::{Context, Result, bail};
use async_trait::async_trait;
use aws_config::{BehaviorVersion, SdkConfig};
use aws_credential_types::Credentials;
use aws_credential_types::provider::{ProvideCredentials, SharedCredentialsProvider};
use aws_smithy_http_client::tls;
use aws_smithy_http_client::tls::rustls_provider::CryptoMode;
use object_store::aws::{AmazonS3Builder, AmazonS3ConfigKey, AwsCredential, resolve_bucket_region};
use object_store::azure::MicrosoftAzureBuilder;
use object_store::gcp::GoogleCloudStorageBuilder;
use object_store::path::Path as ObjectPath;
use object_store::{ClientOptions, CredentialProvider, ObjectStore, ObjectStoreScheme};
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};
use std::time::{Duration, SystemTime};
use url::Url;

/// How long to wait for S3 to say which region a bucket is in.
const REGION_LOOKUP_TIMEOUT: Duration = Duration::from_secs(10);

/// Refresh temporary AWS credentials this long before they expire.
const CREDENTIAL_REFRESH_MARGIN: Duration = Duration::from_secs(5 * 60);

/// Resolve a URL to the object store holding it and the object's path within
/// that store.
pub(crate) fn parse_url(url: &Url) -> Result<(Arc<dyn ObjectStore>, ObjectPath)> {
    let (scheme, path) = supported_scheme(url)?;
    Ok((store_for(url, &scheme)?, path))
}

/// The store kind for `url`, or an error naming the schemes we can read.
pub(crate) fn supported_scheme(url: &Url) -> Result<(ObjectStoreScheme, ObjectPath)> {
    // http(s) URLs are rejected outright, including cloud-hosted ones such as
    // https://bucket.s3.amazonaws.com/...: they are not needed, and keeping only
    // the native schemes means a store is identified by scheme and authority.
    let http = matches!(url.scheme(), "http" | "https");
    match ObjectStoreScheme::parse(url) {
        _ if http => bail!(
            "unsupported URL scheme \"{}\" in {url}; supported schemes are s3, gs, az, abfs, adl and file",
            url.scheme()
        ),
        Ok((ObjectStoreScheme::Http, _)) | Err(_) => bail!(
            "unsupported URL scheme \"{}\" in {url}; supported schemes are s3, gs, az, abfs, adl and file",
            url.scheme()
        ),
        Ok(parsed) => Ok(parsed),
    }
}

/// The store for `url`'s bucket or container, built on first use.
fn store_for(url: &Url, scheme: &ObjectStoreScheme) -> Result<Arc<dyn ObjectStore>> {
    if !matches!(
        scheme,
        ObjectStoreScheme::AmazonS3
            | ObjectStoreScheme::GoogleCloudStorage
            | ObjectStoreScheme::MicrosoftAzure
    ) {
        // Local files, memory and HTTP need no credentials or caching.
        return Ok(object_store::parse_url(url)?.0.into());
    }
    static STORES: OnceLock<Mutex<HashMap<String, Arc<dyn ObjectStore>>>> = OnceLock::new();
    let key = format!("{}://{}", url.scheme(), url.authority());
    // The lock is held while a store is built, so concurrent first uses of a
    // bucket build it once. That serializes first use of different buckets
    // too, which costs nothing in practice: a stage touches few buckets.
    let mut stores = STORES.get_or_init(Mutex::default).lock().unwrap();
    if let Some(store) = stores.get(&key) {
        return Ok(store.clone());
    }
    let store: Arc<dyn ObjectStore> = match scheme {
        ObjectStoreScheme::AmazonS3 => Arc::new(s3_builder(url)?.build()?),
        ObjectStoreScheme::GoogleCloudStorage => Arc::new(
            GoogleCloudStorageBuilder::from_env()
                .with_url(url.as_str())
                .build()?,
        ),
        _ => Arc::new(
            MicrosoftAzureBuilder::from_env()
                .with_url(url.as_str())
                .build()?,
        ),
    };
    stores.insert(key, store.clone());
    Ok(store)
}

fn s3_builder(url: &Url) -> Result<AmazonS3Builder> {
    let sdk = aws_sdk_config();
    let mut builder = AmazonS3Builder::from_env().with_url(url.as_str());
    if let Some(provider) = sdk.credentials_provider() {
        builder = builder.with_credentials(Arc::new(SdkCredentials::new(provider)));
    }
    // A custom endpoint (MinIO and other S3-compatible stores) keeps whatever
    // region it was configured with: the lookup below only works against AWS.
    if builder
        .get_config_value(&AmazonS3ConfigKey::Endpoint)
        .is_none()
    {
        // The builder only parses `with_url` in `build()`, so the bucket must
        // come from the URL itself here.
        let bucket = url
            .host_str()
            .filter(|bucket| !bucket.is_empty())
            .with_context(|| format!("no bucket in {url}"))?;
        let options = ClientOptions::new().with_timeout(REGION_LOOKUP_TIMEOUT);
        match runtime().block_on(resolve_bucket_region(bucket, &options)) {
            Ok(region) => builder = builder.with_region(region),
            // Fall back to the configured region, if any, rather than fail
            // outright: the request itself will report a wrong region.
            Err(err) => {
                log::error!("could not look up the region of S3 bucket {bucket}: {err}");
                if let Some(region) = sdk.region() {
                    builder = builder.with_region(region.as_ref());
                }
            }
        }
    }
    Ok(builder)
}

/// The AWS SDK's shared configuration, loaded once per process.
fn aws_sdk_config() -> &'static SdkConfig {
    static CONFIG: OnceLock<SdkConfig> = OnceLock::new();
    CONFIG.get_or_init(|| {
        // aws-config's default HTTP client would pull in aws-lc-rs, which does
        // not build under our toolchain; use rustls on ring instead.
        let http_client = aws_smithy_http_client::Builder::new()
            .tls_provider(tls::Provider::Rustls(CryptoMode::Ring))
            .build_https();
        runtime().block_on(
            aws_config::defaults(BehaviorVersion::latest())
                .http_client(http_client)
                .load(),
        )
    })
}

/// Supplies `object_store` with credentials from `aws-config`'s provider.
///
/// `object_store` asks for a credential on every request, so this caches the
/// last one and fetches a new one only as it nears expiry.
#[derive(Debug)]
struct SdkCredentials {
    provider: SharedCredentialsProvider,
    cached: tokio::sync::Mutex<Option<(Credentials, Arc<AwsCredential>)>>,
}

impl SdkCredentials {
    fn new(provider: SharedCredentialsProvider) -> Self {
        Self {
            provider,
            cached: tokio::sync::Mutex::new(None),
        }
    }
}

#[async_trait]
impl CredentialProvider for SdkCredentials {
    type Credential = AwsCredential;

    async fn get_credential(&self) -> object_store::Result<Arc<AwsCredential>> {
        let mut cached = self.cached.lock().await;
        if let Some((credentials, credential)) = cached.as_ref()
            && !expires_soon(credentials)
        {
            return Ok(credential.clone());
        }
        let credentials = self.provider.provide_credentials().await.map_err(|err| {
            object_store::Error::Generic {
                store: "S3",
                source: Box::new(err),
            }
        })?;
        let credential = Arc::new(AwsCredential {
            key_id: credentials.access_key_id().to_string(),
            secret_key: credentials.secret_access_key().to_string(),
            token: credentials.session_token().map(str::to_string),
        });
        *cached = Some((credentials, credential.clone()));
        Ok(credential)
    }
}

fn expires_soon(credentials: &Credentials) -> bool {
    credentials
        .expiry()
        .is_some_and(|expiry| expiry <= SystemTime::now() + CREDENTIAL_REFRESH_MARGIN)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn credentials(expiry: Option<SystemTime>) -> Credentials {
        Credentials::new("key", "secret", Some("token".into()), expiry, "test")
    }

    #[test]
    fn credentials_without_an_expiry_never_expire() {
        assert!(!expires_soon(&credentials(None)));
    }

    #[test]
    fn credentials_are_refreshed_shortly_before_they_expire() {
        let now = SystemTime::now();
        assert!(expires_soon(&credentials(Some(
            now + Duration::from_secs(60)
        ))));
        assert!(!expires_soon(&credentials(Some(
            now + Duration::from_secs(3600)
        ))));
    }

    #[test]
    fn a_cached_credential_is_reused_until_it_nears_expiry() {
        #[derive(Debug)]
        struct Counting(std::sync::atomic::AtomicUsize, Option<SystemTime>);
        impl ProvideCredentials for Counting {
            fn provide_credentials<'a>(
                &'a self,
            ) -> aws_credential_types::provider::future::ProvideCredentials<'a>
            where
                Self: 'a,
            {
                let n = self.0.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                aws_credential_types::provider::future::ProvideCredentials::ready(Ok(
                    Credentials::new(format!("key{n}"), "secret", None, self.1, "test"),
                ))
            }
        }
        let fetch = |provider: &SdkCredentials| {
            runtime()
                .block_on(provider.get_credential())
                .unwrap()
                .key_id
                .clone()
        };

        let lasting = SdkCredentials::new(SharedCredentialsProvider::new(Counting(
            std::sync::atomic::AtomicUsize::default(),
            None,
        )));
        assert_eq!(fetch(&lasting), "key0");
        assert_eq!(fetch(&lasting), "key0");

        let expiring = SdkCredentials::new(SharedCredentialsProvider::new(Counting(
            std::sync::atomic::AtomicUsize::default(),
            Some(SystemTime::now()),
        )));
        assert_eq!(fetch(&expiring), "key0");
        assert_eq!(fetch(&expiring), "key1");
    }

    #[test]
    fn an_unsupported_scheme_is_a_clear_error() {
        for s in [
            "ftp://host/x.fastq",
            "hdfs://nn/x",
            "https://example.com/x.fastq",
        ] {
            let path = crate::UniversalPath::from(s);
            assert!(path.is_remote(), "{s}");
            let err = format!("{:#}", path.open_stream().err().unwrap());
            assert!(err.contains("unsupported URL scheme"), "{err}");
        }
    }

    #[test]
    fn concurrent_first_uses_of_a_bucket_share_one_store() {
        let url = Url::parse("gs://concurrent-bucket/x").unwrap();
        let barrier = std::sync::Barrier::new(8);
        let stores: Vec<_> = std::thread::scope(|scope| {
            let handles: Vec<_> = (0..8)
                .map(|_| {
                    scope.spawn(|| {
                        barrier.wait();
                        parse_url(&url).unwrap().0
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        assert!(stores.iter().all(|s| Arc::ptr_eq(s, &stores[0])));
    }

    #[test]
    fn https_urls_are_unsupported_even_for_cloud_hosts() {
        for s in [
            "https://bucket.s3.amazonaws.com/key",
            "https://storage.googleapis.com/bucket/key",
            "https://account.blob.core.windows.net/container/key",
        ] {
            let err = supported_scheme(&Url::parse(s).unwrap()).unwrap_err();
            assert!(err.to_string().contains("unsupported URL scheme"), "{err}");
        }
    }

    #[test]
    fn stores_are_built_once_per_bucket() {
        let a = Url::parse("gs://bucket/a").unwrap();
        let b = Url::parse("gs://bucket/b").unwrap();
        let (sa, pa) = parse_url(&a).unwrap();
        let (sb, pb) = parse_url(&b).unwrap();
        assert!(Arc::ptr_eq(&sa, &sb));
        assert_eq!(pa.as_ref(), "a");
        assert_eq!(pb.as_ref(), "b");
    }
}

#[cfg(test)]
mod network_tests {
    use super::*;

    #[test]
    #[ignore = "needs network access to AWS"]
    fn resolves_a_public_bucket_region() {
        let options = ClientOptions::new().with_timeout(REGION_LOOKUP_TIMEOUT);
        let region = runtime()
            .block_on(resolve_bucket_region("sentinel-cogs", &options))
            .unwrap();
        assert_eq!(region, "us-west-2");
    }

    #[test]
    #[ignore = "needs network access to AWS"]
    fn the_s3_builder_uses_the_urls_bucket_and_its_region() {
        let url = Url::parse("s3://sentinel-cogs/sentinel-s2-l2a-cogs/").unwrap();
        let builder = s3_builder(&url).unwrap();
        assert_eq!(
            builder
                .get_config_value(&AmazonS3ConfigKey::Region)
                .as_deref(),
            Some("us-west-2")
        );
    }

    #[test]
    #[ignore = "needs this machine's AWS credentials"]
    fn the_sdk_chain_finds_this_machines_credentials() {
        let provider = aws_sdk_config().credentials_provider().unwrap();
        match runtime().block_on(provider.provide_credentials()) {
            Ok(c) => eprintln!("credentials found, expiry set: {}", c.expiry().is_some()),
            Err(e) => panic!("no credentials: {e}"),
        }
    }
}
