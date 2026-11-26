"""This file contains the workspace rules for the anaconda distribution.

To use, add
```
    load(":conda_spec.bzl", "anaconda_workspace")
    anaconda_workspace()
```
to your `WORKSPACE` file.
"""

load("@tenx_bazel_rules//rules:anaconda_repository.bzl", "anaconda_repository")
load("@tenx_bazel_rules//rules:conda_package_repository.bzl", "conda_package_repository")

def anaconda_workspace(name = "anaconda"):
    """Create remote repositories to download each conda package.

    Also create the repository rule to generate the complete distribution.  In
    general, other targets should depend on targets in the `@anaconda`
    repository, rather than individual package repositories.

    Args:
        name (string): The name of the top level distribution repo.
    """
    conda_package_repository(
        name = "conda_package__python_abi3_support",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "_python_abi3_support-1.0-hd8ed1ab_3",
        sha256 = "2a7204314663eeda5dec482a956f0e2eaf289bd5b9953eaaaad0e81aa64638f2",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_adlfs",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "adlfs-2026.8.0-pyhd8ed1ab_0",
        sha256 = "39fbbb4faa3ad4bf1f879f7d16d0d17e220bcf13a3754fdb5b28fed482d19b62",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aiobotocore",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "aiobotocore-3.10.0-pyh5ded981_0",
        sha256 = "b1be3d209a0c8cc50163074e6e8f0ee4c9fd616445c2afdf7b69c836dc1581f1",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aiohappyeyeballs",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "aiohappyeyeballs-2.7.1-pyhd8ed1ab_0",
        sha256 = "5ef589e5fd3736439781a9d48e68ce1e723b7081a471c02169908198eba4f448",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aiohttp",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aiohttp-3.14.5-py312h8b7ec3f_0",
        sha256 = "5d1da5a10fa2e296cbfd345cca3a0f82d985e480e14ec40fe206ddb777dc3a2b",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aioitertools",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "aioitertools-0.13.0-pyhd8ed1ab_0",
        sha256 = "41bc8d85274c5badabe6c333cdd2e77e9c6bc0fb64251211988a71e1fd83486b",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aiosignal",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "aiosignal-1.4.0-pyhd8ed1ab_0",
        sha256 = "8dc149a6828d19bf104ea96382a9d04dae185d4a03cc6beb1bc7b84c428e3ca2",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_altair",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "altair-6.3.0-pyh5ded981_0",
        sha256 = "dcc425f65b863c7806354542638b6faa360a7863463a14b6d5bbeb976a6cdb47",
        archive_type = "conda",
        extra_deps = ["pyarrow"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_amqp",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "amqp-5.4.2-pyhd8ed1ab_0",
        sha256 = "7d65ce7432561157c4a1415ad781f6af29ea25432107355d39e59370fe42b097",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_attrs",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "attrs-26.1.0-pyhcf101f3_0",
        sha256 = "1b6124230bb4e571b1b9401537ecff575b7b109cc3a21ee019f65e083b8399ab",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aws_c_auth",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aws-c-auth-1.0.0-h7648d90_2",
        sha256 = "fa688894e3c774161b0ce2e3a396090bb60847721f52984c130e5fbd727f9a18",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aws_c_cal",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aws-c-cal-1.0.0-hcf7459e_1",
        sha256 = "f56035cbb113894bb56101721bf1ac74ec8facf15ceb2ca6eedc991f11a7411f",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aws_c_common",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aws-c-common-1.0.5-hebe6cf0_0",
        sha256 = "d921167849562b01cb98b56acd459180ffd69f9c7f14412f5b2dc4e7233c0a19",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aws_c_compression",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aws-c-compression-1.0.0-ha404f16_1",
        sha256 = "486b614563ca593b1660e46c986e0e8f4fbafb08ce6c2b45acc8dc909aafe84e",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aws_c_http",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aws-c-http-1.0.0-h392d1a3_1",
        sha256 = "e34e5700f6d06294206dcf804a99a4413dc051ea02763234fc7c76a3521f659b",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aws_c_io",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aws-c-io-1.0.0-h07ba609_0",
        sha256 = "eef9e50eb04c2b13c1a116f81c7577b7b500c14d01c3b8bd4f72231d47f192c6",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aws_c_s3",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aws-c-s3-1.0.0-hfe03eda_1",
        sha256 = "d6d4543b0f1acc614d4245245d9760e8dcf734785bd8bbcd0e7a9cff2271b026",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aws_c_sdkutils",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aws-c-sdkutils-1.0.1-ha404f16_0",
        sha256 = "d19396b846746d8713cec74e390f691afcbbb75c970f3d896f4fb1e258658179",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_aws_checksums",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "aws-checksums-1.0.1-ha404f16_0",
        sha256 = "db94279f762df7cd6dd58cd9579373c69f2c024e3d91e5db0441f4726c2895cd",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_azure_core",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "azure-core-1.41.0-pyhd8ed1ab_0",
        sha256 = "fc46c9078396a558e42871e111c1bf88d3bb16afd4cf8f9887125f83b647cea9",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_azure_identity",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "azure-identity-1.27.0-pyhd8ed1ab_0",
        sha256 = "3a5c631ef61385216d9583f957831abdbf5288c8f476acd682e20c2b066519e0",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_azure_storage_blob",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "azure-storage-blob-12.31.1-pyhd8ed1ab_0",
        sha256 = "9860b2ddfe7a2ed924a5f6061524d32132ac2c89f9ef979d4d52c4092faf0047",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_backports_zstd",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "backports.zstd-1.8.0-py312hf114f2f_1",
        sha256 = "f3d597ccd76e058a040520432c699dc338d46968621a083418f0e985c110d060",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_billiard",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "billiard-4.3.2-py312h5cc1888_0",
        sha256 = "7e259a1212cad89e138cccfc27ef3b0a754f2b48628fc56fa1f228ee5918f0fb",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_biopython",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "biopython-1.88-py312h5cc1888_1",
        sha256 = "3def2a81e90dc04384e1ef75e6cbeccd749e2a9c49b79ba0b0e4a1a58cfabbd1",
        exclude = ["lib/python*/site-packages/Bio/Entrez/DTDs"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_blinker",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "blinker-1.9.0-pyhff2d567_0",
        sha256 = "f7efd22b5c15b400ed84a996d777b6327e5c402e79e3c534a7e086236f1eb2dc",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_blosc",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "blosc-1.21.7-h3f4a69f_0",
        sha256 = "9f8cfddb118238da49936cab81e8364937619f46f9936a48cbe77131469fe55f",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_boto3",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "boto3-1.43.117-pyhd8ed1ab_0",
        sha256 = "ca8e5bea3928d4aaed298bd1080d713778cdcd871ee5650d0933e088c6f74f85",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_botocore",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "botocore-1.43.117-pyhd8ed1ab_0",
        sha256 = "37a85f065d23210f53225be39ae3c2d01be8ced15a96213d975068417d71dea1",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_brotli_python",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "brotli-python-1.2.1-py312he9c40d5_0",
        sha256 = "eaefe3a5d0dc0e586b38ea943c406b768cd4fa5886c424f88039526fc31ab62e",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_bzip2",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "bzip2-1.0.8-hda65f42_10",
        sha256 = "1a0d382c515ebf55f8ee1f38c8b81bc95af5c2acc42ad53b66bc5df932032f96",
        exclude = ["man"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_c_ares",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "c-ares-1.34.9-hebe6cf0_0",
        sha256 = "bd95dd25b80b5c4faf5349542377bf89b2794e23d0f7aa7f1c431e4f3b633f3c",
        archive_type = "conda",
        exclude = ["share/man"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_c_blosc2",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "c-blosc2-3.3.5-hea3f660_0",
        sha256 = "2881ecde436dd23cbd889dedb1226b241be6b4ade309404c1eb02fc83bf2d197",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_ca_certificates",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "ca-certificates-2026.10.23-hbd8a1cb_0",
        sha256 = "95619b9c1184be7175392eeb0ee7eeb5ccf25d280951f4225f2d62e725790be3",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_cached_property",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "cached_property-2.0.1-pyhcf101f3_0",
        sha256 = "4bd96dab5a434e4ee59fb6910cae704d4c5b453907d4886272a9943d37e42b6f",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_cairo",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "cairo-1.18.6-h3c89d7e_0",
        sha256 = "5d0efc6f9981468aca72897460d9b2d17b74dff72787f20a9d2330e214064515",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_celery",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "celery-5.6.3-pyhc364b38_0",
        sha256 = "48a6a8b27fcaed2596a424010a22284d9a9205db698f083e0936692a9de9e661",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_certifi",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "certifi-2026.10.23-pyhd8ed1ab_3",
        sha256 = "e17d21d2f133cae8eede0eef5a8acfa076b1999d00f11e714e1d18c2c8fd02c6",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_cffi",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "cffi-2.1.1-py312h703531f_3",
        sha256 = "7c6e8b24d62e0bfa5d14050cd29053778f399feefa7d6887b04575210285a849",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_charset_normalizer",
        base_urls = [
            "https://conda.anaconda.org/conda-forge/noarch",
            "https://conda.anaconda.org/conda-forge/linux-64",
        ],
        dist_name = "charset-normalizer-3.5.2-h1114479_0",
        sha256 = "e4f04b45d68716fcc47c808aeacbf165f6f295fb91bd20b91aa38942b8d2cdc6",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_click",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "click-8.5.0-pyh5ded981_0",
        sha256 = "9afb0c2c089330321a219c7ee5a25313bd574d4024be606cbb33e7a5735df662",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_click_didyoumean",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "click-didyoumean-0.3.1-pyhd8ed1ab_1",
        sha256 = "f3e6540088db593707766aa30abe184463e4842182012ffb81e1cc784dbdc436",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_click_plugins",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "click-plugins-1.1.1.2-pyhd8ed1ab_0",
        sha256 = "ba1ee6e2b2be3da41d70d0d51d1159010de900aa3f33fceaea8c52e9bd30a26e",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_click_repl",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "click-repl-0.4.1-pyh5ded981_0",
        sha256 = "486809cd9d63eddf08ada6f013b07dfd3985cd11d215d188f240a1a78587fcdc",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_cloudpickle",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "cloudpickle-3.1.2-pyhcf101f3_1",
        sha256 = "4c287c2721d8a34c94928be8fe0e9a85754e90189dd4384a31b1806856b50a67",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_cpython",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "cpython-3.12.16-py312hd8ed1ab_0",
        sha256 = "a42d8eb23bf9ac1c70355875b336605bd264d1167cb7174f4510da392b417da7",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_cryptography",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "cryptography-50.0.2-py311hc91d8b8_0",
        sha256 = "d1956b37648b45d54e884d765223974fe6e26d4e7ea248cd08c625ba8cd823ab",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_cython",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "cython-3.3.1-py312h03570ca_0",
        sha256 = "08eae1f2a25f8bfe6e50feedc92019a729dd3a2d2419f0acb14e51768af9f1fa",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_decorator",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "decorator-5.3.1-pyhd8ed1ab_0",
        sha256 = "430bd9d731b265f0bedb3183ac3ecfaa1656390c092b6e864ff8cc1229843c8c",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_eigen",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "eigen-5.0.1-h19c2612_3",
        sha256 = "e134dba3ad3523573d5902ff1222a4033372089ea31efa99e6adaf0aa18f904a",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_exceptiongroup",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "exceptiongroup-1.3.1-pyhd8ed1ab_0",
        sha256 = "ee6cf346d017d954255bbcbdb424cddea4d14e4ed7e9813e429db1d795d01144",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_flask",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "flask-2.2.5-pyhd8ed1ab_0",
        sha256 = "9356ae47278788439770eb9d05bfeb72c39a53a8b10a0e534b612f99b9c18e9b",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_font_ttf_dejavu_sans_mono",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "font-ttf-dejavu-sans-mono-2.37-hab24e00_0",
        sha256 = "58d7f40d2940dd0a8aa28651239adbf5613254df0f75789919c4e6762054403b",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_font_ttf_inconsolata",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "font-ttf-inconsolata-3.000-h77eed37_0",
        sha256 = "c52a29fdac682c20d252facc50f01e7c2e7ceac52aa9817aaf0bb83f7559ec5c",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_font_ttf_source_code_pro",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "font-ttf-source-code-pro-2.038-h77eed37_0",
        sha256 = "00925c8c055a2275614b4d983e1df637245e19058d79fc7dd1a93b8d9fb4b139",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_fontconfig",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "fontconfig-2.18.3-h4db4eae_1",
        sha256 = "5a3eb10b18a97223ab06b3a7f0d7f56658db2f2800e2f2af95836fe3bf55ba63",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_fonts_conda_ecosystem",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "fonts-conda-ecosystem-1-0",
        sha256 = "a997f2f1921bb9c9d76e6fa2f6b408b7fa549edd349a77639c9fe7a23ea93e61",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_fonts_conda_forge",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "fonts-conda-forge-1-hc364b38_1",
        sha256 = "54eea8469786bc2291cc40bca5f46438d3e062a399e8f53f013b6a9f50e98333",
        archive_type = "conda",
        conda_repo = name,
        exclude_deps = ["font-ttf-ubuntu"],
    )
    conda_package_repository(
        name = "conda_package_formulaic",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "formulaic-1.2.2-pyhd8ed1ab_0",
        sha256 = "a6e065128ef1f2b6b2636268409155c1013460babb619e6e8415686305e776ea",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_frozenlist",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "frozenlist-1.8.0-py312hd8b35f9_1",
        sha256 = "c2cd7475baceeb6be89e0c7d498df1b393514a69c3b2c5f0ae0abf130001a112",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_fsspec",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "fsspec-2026.9.0-pyhd8ed1ab_0",
        sha256 = "7d17272012e7479ba58f8a72b522d3e88e6837a04a111a278ff417aa82364255",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_gcsfs",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "gcsfs-2026.10.1-pyhd8ed1ab_0",
        sha256 = "491affce8f2bc42b404b853f4dfd54a4f409aef966a1f915e4439bdff143f563",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_google_api_core",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "google-api-core-2.30.3-pyhcf101f3_0",
        sha256 = "b6ab505ee1da1a8b732c045f4f26c32386f4d2bdf2019d06dab0d2d3c843a701",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_google_auth",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "google-auth-2.62.1-pyh5ded981_0",
        sha256 = "9b745c14d33135995db503a3ea9faeb9c8b8d56f9f7d3b585c66e5af0be425d7",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_google_auth_oauthlib",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "google-auth-oauthlib-1.5.0-pyh5ded981_0",
        sha256 = "d795768a86a6741c2d05be08fadca677c26c98044ddca8a59d440ec0b8519db3",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_google_cloud_core",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "google-cloud-core-2.5.0-pyhcf101f3_1",
        sha256 = "fcef1d51f6de304a23c19ea6b3114dcab9ce54482d9f506f9a3e0b48be514744",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_google_cloud_storage",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "google-cloud-storage-3.13.0-pyhcf101f3_0",
        sha256 = "14bcfb00c86835bfec0f8cefe60f154b411801827518c5edc477b824027f0c1f",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_google_cloud_storage_control",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "google-cloud-storage-control-1.10.0-pyhcf101f3_0",
        sha256 = "13c747e6c4a2352c9673a3127300205c80dfa33ce1826f3551851cca972b72d2",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_google_crc32c",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "google-crc32c-1.9.0-py312h1e8235c_0",
        sha256 = "c7c339268e3b90cd21b6c5deab99b54d6d61fd9ecdbb6dc5256e6031f0558651",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_google_resumable_media",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "google-resumable-media-2.11.0-pyh5ded981_0",
        sha256 = "eea90fde93d5a611dc35a464cd27dd800d29c548971002248a2d9c8c8bbfc928",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_googleapis_common_protos",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "googleapis-common-protos-1.75.0-pyhcf101f3_0",
        sha256 = "987087369159875c17b9686bc22e53a9fbf1a5bdca0078fd92cecd434db367d5",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_googleapis_common_protos_grpc",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "googleapis-common-protos-grpc-1.75.5-pyh5ded981_0",
        sha256 = "49f779a96b3f5b10f04c130a1d75cbe10329f188b7c012c49a8319e4c597ef4f",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_grpc_google_iam_v1",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "grpc-google-iam-v1-0.14.4-pyhcf101f3_0",
        sha256 = "75488b4e061bc8dc699d1914522b38a8404acdc50f41142d82b9202cefa62315",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_grpcio",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "grpcio-1.68.2-py312hacea422_0",
        sha256 = "e245961c8682505ef719ab975503f085a00b1fac1bcb4eb3334919dd8a5e5ce1",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_grpcio_status",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "grpcio-status-1.68.1-pyhd8ed1ab_0",
        sha256 = "cceb83cec7d233e38a70e9be9ce3a1cb5efd87a6ee35ee2d0289e1bb2388921c",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_h2",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "h2-4.4.1-pyhcf101f3_0",
        sha256 = "307dd6ec90140c3cf4171071b0e5e870abec314f4565c1edd5bc433e942cdcc0",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_h5py",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "h5py-3.16.0-nompi_py312h7082e50_105",
        sha256 = "fe79650b3842d3665bbcdb4c83e3abdee626ae12947835980f76b0e51c8265ce",
        exclude = ["lib/python3.*/site-packages/h5py/tests"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_hdf5",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "hdf5-2.2.0-nompi_hdbb200c_101",
        sha256 = "fb979dae9d3e7080e77d965f139caf55a1b10c7f58b4be5e1aec904f6931bbb6",
        exclude = ["share"],
        archive_type = "conda",
        conda_repo = name,
        exclude_deps = ["libgfortran"],
    )
    conda_package_repository(
        name = "conda_package_hpack",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "hpack-4.2.0-pyhd8ed1ab_0",
        sha256 = "fdcea5d7cb314485d3907192ef024c704311548c5b0cbeb390cd1951051e29d2",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_htslib",
        base_urls = ["https://conda.anaconda.org/bioconda/linux-64"],
        dist_name = "htslib-1.25-ha79157c_0",
        sha256 = "a7bbfece33fb2369856bcafad28630f60f4a3083b67ea81f3e1397eea12890d9",
        exclude = ["share/man"],
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_hyperframe",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "hyperframe-6.1.0-pyhd8ed1ab_0",
        sha256 = "77af6f5fe8b62ca07d09ac60127a30d9069fdc3c68d6b256754d0ffb1f7779f8",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_icu",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "icu-78.3-py310h44b86e0_2",
        sha256 = "9f07834f0c546ab14d885ce0366285f61f44e326c0edd1fc63b8294e113ae432",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_idna",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "idna-3.20-pyh5ded981_0",
        sha256 = "e044b1ec829e2e24f971fa3f3408eb26f1db836e521a58f08b0fd9a03fee47be",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_imageio",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "imageio-2.38.1-pyh5ded981_0",
        sha256 = "e09831f5b6f9ee172046ed382b4c5184e4ae129c318744d8d70bb3d6654089b9",
        exclude = ["site-packages/imageio/resources/images"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_importlib_metadata",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "importlib-metadata-10.0.0-pyh5ded981_0",
        sha256 = "43151c94c02fa67e8105cfe64c8c27a1b260b22bae6ddbe9c33b56a9c302e459",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_interface_meta",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "interface_meta-1.3.0-pyhd8ed1ab_1",
        sha256 = "cdd4377e9565f383e3e69f26b43fc1abc892fda591fa724af508e498c2dc0859",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_isodate",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "isodate-0.7.2-pyhd8ed1ab_1",
        sha256 = "845fc87dfaf3f96245ad6ad69c5e5b31b084979f64f9e32157888ee0a08f39ba",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_itsdangerous",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "itsdangerous-2.2.0-pyhd8ed1ab_1",
        sha256 = "1684b7b16eec08efef5302ce298c606b163c18272b69a62b666fbaa61516f170",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_jinja2",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "jinja2-3.1.6-pyhcf101f3_1",
        sha256 = "fc9ca7348a4f25fed2079f2153ecdcf5f9cf2a0bc36c4172420ca09e1849df7b",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_jmespath",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "jmespath-1.1.0-pyhcf101f3_1",
        sha256 = "904d43d5210584004cf8b38f9657c717661ae55b0fb3f60573be974e50653fa1",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_joblib",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "joblib-1.6.0-pyhcf101f3_0",
        sha256 = "96b76ace583404ce4fbc234baa6cdb3de485887913104d4ac51994f9b6656696",
        exclude = ["site-packages/joblib/test"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_jsonschema",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "jsonschema-4.26.0-pyhcf101f3_1",
        sha256 = "328756a4555941d57af4a5f553e5d8598e9f3b37db028f557e30f9f0b3086db6",
        archive_type = "conda",
        exclude = ["site-packages/jsonschema/tests"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_jsonschema_specifications",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "jsonschema-specifications-2025.9.1-pyhcf101f3_0",
        sha256 = "0a4f3b132f0faca10c89fdf3b60e15abb62ded6fa80aebfc007d05965192aa04",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_keyutils",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "keyutils-1.6.3-h7cc23a3_1",
        sha256 = "dd053c96dcb0dcfd59422aefea9d2fe937a190167f34fba7893ec1e10a7e8963",
        exclude = ["share/man"],
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_kombu",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "kombu-5.7.0-pyh5ded981_1",
        sha256 = "25334e79b803bf7f9bfcda7939de0e65f67a28eef6bdb287ee495adf63a46f95",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_krb5",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "krb5-1.22.2-hbc21106_2",
        sha256 = "2a5c38c85e63df84c4e69ee71439841ce570d259ae3060627bb9a49a938d66f4",
        exclude = ["share/man", "share/examples"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_lazy_loader",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "lazy-loader-0.6-pyhd8ed1ab_0",
        sha256 = "861ab479f9997e44ebbf1a9c2f965e48f42990a044df3cb8636f948808de25ab",
        archive_type = "conda",
        exclude = ["site-packages/lazy_loader/tests/fake_pkg"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_lcms2",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "lcms2-2.20-h9073bf1_0",
        sha256 = "f19bd0697093c5ba8b459f02dd3d21c5d953dc49db185fdf7a159153f7e3b7fd",
        exclude = ["share/man"],
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_lerc",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "lerc-4.3.0-he78707d_0",
        sha256 = "467aa52e9ba7a438f17944909e1904399eab863778ab501cf271e30cfa4bc6f3",
        exclude = ["share/man"],
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_libabseil",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libabseil-20240722.0-cxx17_hbbce691_4",
        sha256 = "143a586aa67d50622ef703de57b9d43f44945836d6568e0e7aa174bd8c45e0d4",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libaec",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libaec-1.1.7-h659bb9a_0",
        sha256 = "8433f928a66158f08e7007ee3d8c6bb65af587532a1681409bafc8d3cc16c8fa",
        archive_type = "conda",
        exclude = ["share/man"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libblas",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libblas-3.9.0-20_linux64_mkl",
        sha256 = "9e5f27fca79223a5d38ccdf4c468e798c3684ba01bdb6b4b44e61f2103a298eb",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libcblas",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libcblas-3.9.0-20_linux64_mkl",
        sha256 = "841b4d44e20e5207f4a74ca98176629ead5ba590384ed6b0fe3c8600248c9fef",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libcrc32c",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libcrc32c-1.1.2-h9c3ff4c_0",
        sha256 = "fd1d153962764433fe6233f34a72cdeed5dcf8a883a85769e8295ce940b5b0c5",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libcurl",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libcurl-8.23.0-ha042cf0_0",
        sha256 = "d2db14d80efb4f2e76e76561c633f1767f7543987f2bcb54a067a9d264d432ab",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libdeflate",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libdeflate-1.25-hd45a770_1",
        sha256 = "82e134c8a08b1eed9a2ed8ab578b89aa1730dcde3dea8dd87645ed0637878e54",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_libedit",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libedit-3.1.20260512-pl5321h373387f_0",
        sha256 = "45301f14f4eb66da57cfaf2d265f3eeee73f8b07e99614ee3afc5b26eea91126",
        exclude = ["share/man"],
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_libev",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libev-4.33-h280c20c_3",
        sha256 = "e4418f68d01a6307c4431b585c71b584f40189877364e542ee87deb777f5e85b",
        archive_type = "conda",
        exclude = ["share/man"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libexpat",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libexpat-2.9.0-hd2095e1_0",
        sha256 = "7b930a8b6bc6553cb754b4977a11f9c862c719a652fc2d128d89270992ce8beb",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libffi",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libffi-3.7.0-h81df57d_1",
        sha256 = "c8c7583ef063bc3c430f1d48298e5ad24f796a35c22ed5b14183325825a61106",
        licenses = ["@rules_license//licenses/spdx:MIT"],
        exclude = ["share/info", "share/man"],
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_libfreetype",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libfreetype-2.14.3-ha770c72_2",
        sha256 = "fb12ecb46c30d18d928c0e8fc346ab13b5f6fc8a9cacae4f2f4bb188782586f5",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libfreetype6",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libfreetype6-2.14.3-h5e6c136_2",
        sha256 = "ec607dd5445dd17ff6bf8b7fe6832e5504c226dd91d3aaea7ba83569808b0ce4",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libgcc",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libgcc-16.2.0-ha9f2e26_7",
        sha256 = "e031634c3a928f9594eba868bc46ef5230d6571a364a0c63215b06c4563bfcea",
        archive_type = "conda",
        exclude_deps = ["_openmp_mutex"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libgcc_ng",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libgcc-ng-16.2.0-h69a702a_7",
        sha256 = "03b54d7008de080a17cc2174b0e4acd6d06e1c981b2eb19846f46d8f59966034",
        exclude = [
            "lib/libgomp.so*",
            "x86_64-conda_cos6-linux-gnu/sysroot/lib/libgomp.so*",
            "share/info",
        ],
        exclude_deps = ["_openmp_mutex"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libgcrypt_lib",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libgcrypt-lib-1.12.2-h7cc23a3_2",
        sha256 = "a67e7b569f08459fbd62619cbbc14a0e2da9d9e519feb11ee035bb31c653d1a9",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libgfortran5",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libgfortran5-16.2.0-h6b99dfc_7",
        sha256 = "04dbab12c925b92977bb835dd2f5eda413607afa79f95a554e5a04b07a380322",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libgirepository",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libgirepository-1.86.0-h6d5faa7_3",
        sha256 = "b68d9a3e0b6671e519f324dbb8e48fd74d3b312c1fe96ac91ad629f9c075853b",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libglib",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libglib-2.90.0-h569388d_0",
        sha256 = "9e688e046550415c030c3d08ed9a3fd13a51d7bc56295283b858b6c3070bb9f8",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libgpg_error",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libgpg-error-1.61-hee9eb32_2",
        sha256 = "c43d91e1a5104cbea17372964740206e679689d504eb88779b32a556f25179c3",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libgrpc",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libgrpc-1.68.2-h25350d4_0",
        sha256 = "7bc18db31752d6c445efa771a23d859a4d7e19324ac355fbbfa945024e3003a3",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libhwloc",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libhwloc-2.15.0-default_hd7c4d0c_1001",
        sha256 = "a140f8b94caad6ea27e9deba66a74ae2566976591db8a867677c652add6ee5a0",
        archive_type = "conda",
        exclude = ["share/doc", "share/man"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libiconv",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libiconv-1.18-h0cb94f2_3",
        sha256 = "f943117edb9cd4d9c61cc972eee5a34291dc55ea7a6e9e38da104995841cbcb6",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libjpeg_turbo",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libjpeg-turbo-3.2.1-h7cc23a3_0",
        sha256 = "2f7d092a3212884825c43814575225fde8a9190611bc0e38c55e0dae45e329ac",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_liblapack",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "liblapack-3.9.0-20_linux64_mkl",
        sha256 = "21b4324dd65815f6b5a83c15f0b9a201434d0aa55eeecc37efce7ee70bbbf482",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_liblzma",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "liblzma-5.8.3-hb03c661_1",
        sha256 = "9787df8c22a59c9a70d3e5a10db9ad663485e75e9ccc3f09bd092cb7b95e0dab",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_liblzma_devel",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "liblzma-devel-5.8.3-hb03c661_1",
        sha256 = "adef6e8b60afb684110b06b5310977c6836e1c923ce3ec199f45c0f000b42f20",
        archive_type = "conda",
        conda_repo = name,
        exclude = ["share"],
    )
    conda_package_repository(
        name = "conda_package_libnghttp2",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libnghttp2-1.71.0-hc5e5977_0",
        sha256 = "a4386712ad6d5bc18943b198407c39e2f8ae2fa9c6418bb37bba96f1d382f109",
        archive_type = "conda",
        exclude = ["share/doc", "share/man"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libnsl",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libnsl-2.0.1-hb9d3cd8_1",
        sha256 = "927fe72b054277cde6cb82597d0fcf6baf127dcbce2e0a9d8925a68f1265eef5",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libpng",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libpng-1.6.59-h922cc85_0",
        sha256 = "c7381be8ef713501f6cd2f5ad473e401f2edeaec3c46788296b8dbf0de165e15",
        exclude = ["share/man"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libprotobuf",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libprotobuf-5.28.3-h6128344_1",
        sha256 = "51125ebb8b7152e4a4e69fd2398489c4ec8473195c27cde3cbdf1cb6d18c5493",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libpsl",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libpsl-0.23.1-hd9e3e90_1",
        sha256 = "09e8effdc89bc5d021349318d32b85594f5b8d8e3ab8f90a85b81f8fe695a566",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libpython",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libpython-3.12.16-ha57cdbe_0_cpython",
        sha256 = "71126cad347dfd1be645b1207baa3729e64f055edb5f785dadeb84872480a015",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libre2_11",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libre2-11-2024.07.02-hbbce691_2",
        sha256 = "4420f8362c71251892ba1eeb957c5e445e4e1596c0c651c28d0d8b415fe120c7",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libsecret",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libsecret-0.21.7-h1e2da66_0",
        sha256 = "2f4c634536ee8bccfb9f57b0248ef754d2ad4daa587673b76277cd515a2cbf1c",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libsqlite",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libsqlite-3.54.1-h13e7031_0",
        sha256 = "07b3c98282022f05781122d073f84e944bfb4299946e8457ece3ce6c384ff78e",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libssh2",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libssh2-1.11.1-h6154650_1",
        sha256 = "7e463000fa1cba3f3a6597b776f6ab301d425a96e3bc20d0d9d76a3b9f237aa3",
        exclude = ["share/doc", "share/man"],
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_libstdcxx",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libstdcxx-16.2.0-h934c35e_7",
        sha256 = "fa7018298629fc429971fffd6ecba3d27a7b02e4e890d6a93ea01ffebe8cb745",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libstdcxx_ng",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libstdcxx-ng-16.2.0-hdf11a46_7",
        sha256 = "337f481db36cc357884f05f404ccd1b3a7e0fc1ee48ec5c884e4281d213bc863",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libtiff",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libtiff-4.7.2-hcc2c06a_1",
        sha256 = "10e125da82ca93e09191e66e5a94d566b2cf8d4024e2a0db3a9114297447e0d9",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libuuid",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libuuid-2.42.4-hcfc3c73_1",
        sha256 = "0e2e8f2daa9306e67f046e31092d637431d8cf0a26c407ab22401d108c2d4631",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libwebp_base",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libwebp-base-1.6.0-hd42ef1d_1",
        sha256 = "8415001414f488c85b72b9d8cc2071dfb3981a47bc3c8eb56ef91a57d12eae7f",
        exclude = ["share/man"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libxcb",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libxcb-1.17.0-hb83e432_2",
        sha256 = "7b49e6fd2a584b7f072943e6adf4149677af5121246975278804782d37752837",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_libxcrypt",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libxcrypt-4.4.38-h280c20c_0",
        sha256 = "f7e9292dd219a6435bbb1223da9586c3e70d66d169c5a92f08db3f2127df04e9",
        archive_type = "conda",
        exclude = ["share/man"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libxml2_16",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libxml2-16-2.15.4-hf3af7cc_1",
        sha256 = "d1906463070c21f3215cd5de93164f31c44d5bac6ae9b5d8f5adf42b1e304039",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libxml2",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libxml2-2.15.4-h7df9aa5_1",
        sha256 = "8c32be9e8720bc413d2b4267517459d7d71fad4a5f398a2aa8319b6d7b8a00e6",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_libzlib",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "libzlib-1.3.2-h25fd6f3_3",
        sha256 = "eb8a0db0aa570124f7d2a93d7c7f596e3390df5e047818d873baad32985fc736",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_llvm_openmp",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "llvm-openmp-23.1.5-h7148c6a_0",
        sha256 = "f4b1e7295d81a34f604cc2a16d620cc39b3e190618f0df50a1c654bd59764dc8",
        archive_type = "conda",
        exclude = ["lib/libomptarget.rtl.*"],
        exclude_deps = ["zstd", "libzlib"],
        patch_cmds = ["ln -s libomp.so lib/libgomp.so.1"],
        patch_args = ["-p1"],
        patches = ["@cellranger//third-party/conda:intel-openmp-symlinks.patch"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_lz4",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "lz4-4.4.5-py312hc6a72db_2",
        sha256 = "3e840f3334eb0b73056c037d7e885c84dc6f1dd77d7130ac51fd51aa1fb33d88",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_lz4_c",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "lz4-c-1.10.0-hee9eb32_2",
        sha256 = "b8c0e930183e6b7f83cd35ace102f2b8c2f0faae41dc05255dc72f247dfc556a",
        exclude = ["share/man"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_markupsafe",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "markupsafe-3.0.4-py312h8b7ec3f_4",
        sha256 = "f4b991bec24a52c8c20f790f17b15b98337da3a42ba1996f6cbafe4c7a6f69d5",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_mkl",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "mkl-2023.2.0-ha770c72_50498",
        sha256 = "cafca5b96c1431757909fa11942cb57056870d3fede2eb6bbc138f5ed86679a4",
        exclude = [
            "lib/libmkl_*avx512_mic.so.1",
            "lib/libmkl_blacs_*mpi_*.so*",
            "lib/libmkl_blacs_sgimpt*.so*",
            "lib/libmkl_pgi_thread.so*",
            "lib/libmkl_scalapack*.so*",
            "lib/libmkl_*_ilp64.so*",
        ],
        patch_args = ["-p1"],
        patches = ["@cellranger//third-party/conda:mkl-libblas-symlinks.patch"],
        patch_cmds = [
            "ln -s libmkl_rt.so.2 lib/libblas.so",
            "ln -s libmkl_rt.so.2 lib/libblas.so.3",
            "ln -s libmkl_rt.so.2 lib/libcblas.so",
            "ln -s libmkl_rt.so.2 lib/libcblas.so.3",
            "ln -s libmkl_rt.so.2 lib/liblapack.so",
            "ln -s libmkl_rt.so.2 lib/liblapack.so.3",
        ],
        exclude_deps = ["_openmp_mutex"],
        extra_deps = ["llvm-openmp"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_mkl_include",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "mkl-include-2023.2.0-ha770c72_50498",
        sha256 = "667e3250ec4ae0d34430533508f982cb81b9915881540cc07a182aa59e4db23c",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_mkl_service",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "mkl-service-2.4.1-py312hb582d3c_1",
        sha256 = "01ebb935c4f100e54fa82182bdc2d1554c10243ddfcd32d1e44cc8aba589aa6f",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_msal",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "msal-1.39.0-pyhd8ed1ab_0",
        sha256 = "59b13da29dc668fc8d4a01319cbf78fbb1faaadbde12b16c9d862020e7470f4f",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_msal_extensions",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "msal_extensions-1.3.1-py312h7900ff3_1",
        sha256 = "e2475aab5cf20b44700431c4e44ecfd4961bb19a67a7f016b00c7fa051832ebf",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_multidict",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "multidict-7.2.1-py312hfd18d64_0",
        sha256 = "d14b193ec98dac05fde3feec813b28b9e138f345844968328dfcf678c9bb06a7",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_narwhals",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "narwhals-2.28.0-pyh5ded981_0",
        sha256 = "d69b3266672eb731d5a92efdffa5e17bef4f08f08ccfb11053eb537a8a6686da",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_ncurses",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "ncurses-6.6-hdb14827_1",
        sha256 = "5d46557214ed184381dafe835b7c94a474a1c3b307a08a250b1ea4779b44ffb3",
        licenses = ["@rules_license//licenses/spdx:MIT-open-group"],
        exclude = [
            "share/terminfo/[A-Z]",
            "share/terminfo/d/darwin*",
            "share/terminfo/n/n7900",
            "share/terminfo/n/ncr*",
        ],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_networkx",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "networkx-3.7-pyhc364b38_0",
        sha256 = "9458e13767779d5db48c035ba27a1af843fde5187d34c17b60076e18835e8637",
        exclude = ["share/doc"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_numexpr",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "numexpr-2.10.1-mkl_py312h791fadb_2",
        sha256 = "e36e16a29da93bf1f18d58a49f0319b3ebed91bc994b2e8ee6d4cb59218eea61",
        exclude = ["lib/python*/site-packages/numexpr/tests"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_numpy",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "numpy-2.5.4-py312he827f4e_0",
        sha256 = "8d562d8fcc44a93c65793a361f39a75712bb3cf2aa1d1a09bcc8ef072e54a1c3",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_oauthlib",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "oauthlib-4.0.1-pyh5ded981_0",
        sha256 = "404a880006c32764b3079753e8efbb8a32d9e3c9d0f234fb9dae5e41a6ea63ec",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_onnxruntime",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "onnxruntime-1.31.0-py312h16c82da_0_cpu",
        sha256 = "3c0861a8294c7961db630a1256945be13952f0e2f223bad83657f8b9a3f271a2",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_openjpeg",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "openjpeg-2.5.4-heb1ab33_2",
        sha256 = "131688a88bea8da92fe418c4558c5073435e2848911bc4c836c3a9dd5994b4aa",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_openssl",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "openssl-3.6.5-h781a0a9_0",
        sha256 = "9c1533f1cf784f0e250919c0c9762d0b0e6bc727a79290ffb7cea1ceca1d038c",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_packaging",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "packaging-26.3-pyhc364b38_0",
        sha256 = "c432626b16768b8dab228bfb706f7060c2d462a21c516d240f68f2f902b5a044",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pandas",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "pandas-2.3.3-py312hf79963d_1",
        sha256 = "f633d5f9b28e4a8f66a6ec9c89ef1b6743b880b0511330184b4ab9b7e2dda247",
        exclude = ["lib/python3.*/site-packages/pandas/tests"],
        extra_deps = ["pytables"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_patsy",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "patsy-1.0.3-pyhcf101f3_0",
        sha256 = "d204290be1e2d895ebd945ffd310ff00ea6a7670fe20a92a04ade7d197cdadf5",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pcre2",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "pcre2-10.47-h8b3dc9c_1",
        sha256 = "9ebb10a4eb3be51ae67d85c679f5a7a50cb040ed25c783e6331a225ea09991d4",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pillow",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "pillow-13.0.0-py312h38079b3_0",
        sha256 = "68462fdd07bb502f791338e88976d741265ec5ab9abe2e63126ed86d9787fa64",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_pixman",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "pixman-0.46.4-h54a6638_3",
        sha256 = "829d8288764282de5a9f7b9169acb75cc7dc0b6c3fe2535cfe87dea3436bbc5d",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_plotly",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "plotly-7.1.0-pyhd8ed1ab_0",
        sha256 = "156c3109d9fbe41b61b1b4001d59ebedbec17c803ee1dab878444bce0516bd44",
        license_file = "info/licenses/LICENSE0.txt",
        archive_type = "conda",
        exclude = [
            "lib/python3.*/site-packages/plotly/graph_objs/*/__pycache__",
            "lib/python3.*/site-packages/plotly/graph_objs/*/*/__pycache__",
            "lib/python3.*/site-packages/plotly/graph_objs/*/*/*/__pycache__",
            "lib/python3.*/site-packages/plotly/graph_objs/*/*/*/*/__pycache__",
            "lib/python3.*/site-packages/plotly/validators/*/__pycache__",
            "lib/python3.*/site-packages/plotly/validators/*/*/__pycache__",
            "lib/python3.*/site-packages/plotly/validators/*/*/*/__pycache__",
            "lib/python3.*/site-packages/plotly/validators/*/*/*/*/__pycache__",
            "lib/python3.*/python-scripts",
        ],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_polars",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "polars-1.44.2-pyh3138b34_0",
        sha256 = "df9834da83b1eab9296aae08b4b00516be213ba0610fd3592426df2d2e025123",
        archive_type = "conda",
        extra_deps = ["pyarrow", "polars-runtime-compat"],
        exclude_deps = ["polars-runtime-32"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_polars_runtime_compat",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "polars-runtime-compat-1.44.2-py311haeeaf9e_0",
        sha256 = "45bd64cf53ebe5b81911d91b20836d801acc91f617274fdd4a0e99385bb60973",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_portalocker",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "portalocker-3.2.0-py312h7900ff3_2",
        sha256 = "ee1f7b0a81cc9049fbe88942553d3b5cc2d479a821afaaef26c8e55520c292cb",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_prompt_toolkit",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "prompt-toolkit-3.0.53-pyha770c72_0",
        sha256 = "efe8def2c93aa34cd8d3c9af1dc4c7d312791cf769d8b2b615e32733e6df6051",
        archive_type = "conda",
        exclude_deps = ["prompt_toolkit"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_propcache",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "propcache-0.5.4-py312hfd18d64_2",
        sha256 = "e045edbe54d9b7301b981a92057b73bc205200d0989a09542a93c38b89a43126",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_proto_plus",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "proto-plus-1.28.2-pyhcf101f3_0",
        sha256 = "4c83dfcdf6c88898f70856cba74b7e140d9c828eb37a29e8b1bafb36052e076a",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_protobuf",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "protobuf-5.28.3-py312h2ec8cdc_0",
        sha256 = "acb2e0ee948e3941f8ed191cb77f654e06538638aed8ccd71cbc78a15242ebbb",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pthread_stubs",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "pthread-stubs-0.4-h7cc23a3_1004",
        sha256 = "4a44fd00ea73b79ca2c89b0727b9ccf61c506ead71e67a9abfa4c590042b5a4a",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_py_cpuinfo",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "py-cpuinfo-9.0.0-pyhd8ed1ab_1",
        sha256 = "6d8f03c13d085a569fde931892cded813474acbef2e03381a1a87f420c7da035",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_pyasn1",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "pyasn1-0.6.5-pyh5ded981_0",
        sha256 = "89173347e653e421e61782fd0ec5b1977bcd952e126d708f17a30f316a14f064",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pyasn1_modules",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "pyasn1-modules-0.4.2-pyhd8ed1ab_0",
        sha256 = "5495061f5d3d6b82b74d400273c586e7c1f1700183de1d2d1688e900071687cb",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pycairo",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "pycairo-1.29.2-py312h33cdcd1_0",
        sha256 = "de4c0e2245238ef8d39b0a7493206e88e0dc80264635664cfdd195b05677616a",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pycparser",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "pycparser-3.12-pyh5ded981_1",
        sha256 = "eefb1b2140c1a6c33a85186f954e857e1a824365deeda4e11db9b99c1b5950aa",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pycurl",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "pycurl-7.48.0-py312h5809387_0",
        sha256 = "98140d099dd9e3346ba2c3543d9111e30d3a278a3e9c38971f6477681fadf342",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pyfaidx",
        base_urls = ["https://conda.anaconda.org/bioconda/noarch"],
        dist_name = "pyfaidx-0.9.2.2-pyhdfd78af_0",
        sha256 = "abf034f944769a094b692887d7303f205f05e0342803f577ea60d23d53c4598c",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_pygobject",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "pygobject-3.58.1-py312hcb680a2_0",
        sha256 = "b0e68ed07868327b672f9a65ad0cfb065bd32284157f8dc04141242ddf52e1f4",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pyjwt",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "pyjwt-2.15.1-pyh5ded981_0",
        sha256 = "aac9df67e9c6a8f092c46d1eeea393f6d6de756e0c0deac038b79ab68c485fb8",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pysam",
        base_urls = ["https://conda.anaconda.org/bioconda/linux-64"],
        dist_name = "pysam-0.24.1-py312hf5ad864_0",
        sha256 = "4def236b4cca685d6fec7810a6e833a2988ae21453eb8d55e3e212a26e66dcc0",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_pysocks",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "pysocks-1.7.1-pyha55dd90_7",
        sha256 = "ba3b032fa52709ce0d9fd388f63d330a026754587a2f461117cac9ab73d8d0d8",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_pytables",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "pytables-3.11.1-py312hf79d073_6",
        sha256 = "3966d9a42a366ad9aa15ad62d43abde54500ac360afac20a649baa2d999906e2",
        patch_args = ["-p1"],
        patches = ["@cellranger//third-party/conda:pytables-3.10.2-perms.patch"],
        exclude = [
            "lib/python3.*/site-packages/tables/tests/*.h5",
            "lib/python3.*/site-packages/tables/tests/*.mat",
            "lib/python3.*/site-packages/tables/tests/*/*",
        ],
        exclude_deps = ["lzo"],
        extra_deps = ["setuptools"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_python",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "python-3.12.16-h5f976f7_0_cpython",
        sha256 = "a40188b47c3995bc42a33820be4d780af5c11cc295409413fb925549f0abfe92",
        exclude = [
            "lib/python*/lib2to3",
            "lib/python*/distutils/tests",
            "lib/python*/ensurepip",
            "lib/python*/idlelib/idle_test",
            "lib/python*/test",
            "doc",
            "share/man",
        ],
        exclude_deps = ["ld_impl_linux-64", "readline", "tk"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_python_abi3",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "python-abi3-3.12-he1d15d4_3",
        sha256 = "c3f2c6c2a4d5c8825b93a091805b550447f8abdccfa4319c5049faea550ba046",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_python_dateutil",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "python-dateutil-2.9.0.post0-pyhe01879c_2",
        sha256 = "d6a17ece93bbd5139e02d2bd7dbfa80bee1a4261dced63f65f679121686bf664",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_python_flatbuffers",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "python-flatbuffers-25.12.19-pyh9d96877_0",
        sha256 = "dff2f2fc462996f71686c05a0fba78a0dc919034ef8d879dd8366534ad64c0f1",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_python_gil",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "python-gil-3.12.16-hd8ed1ab_0",
        sha256 = "aac9a1b426b63a59caf3225b9bd57dce6555650f20a3c2af7b555e574280e0c8",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_python_tzdata",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "python-tzdata-2026.6-pyh5ded981_0",
        sha256 = "bb29725d0d84f5e98f221f2f0afbad4a44cd67b016ab48388592c940bbd75a5e",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_python_abi",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "python_abi-3.12-9_cp312",
        sha256 = "ee9c2922e07afc85fc82d5fa82c9ac2c79da3be3283a5e17bf2f2ae38dbd02fb",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pytz",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "pytz-2026.6-pyh5ded981_0",
        sha256 = "624d4243a9a2ebec6349587d34bd64c8b04ab6ed174acf102e02a441afde5ae0",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pyu2f",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "pyu2f-0.1.5-pyhd8ed1ab_1",
        sha256 = "991caa5408aea018488a2c94e915c11792b9321b0ef64401f4829ebd0abfb3c0",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_pyvcf3",
        base_urls = [
            "https://conda.anaconda.org/bioconda/linux-64",
            "https://conda.anaconda.org/bioconda/noarch",
        ],
        dist_name = "pyvcf3-1.0.4-py312h0fa9677_0",
        sha256 = "998f6d9663fc6549ab4f9d9a8c814ad83f8dc3a7fd33b0080f3a3b15c519e3f4",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_re2",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "re2-2024.07.02-h9925aae_2",
        sha256 = "d213c44958d49ce7e0d4d5b81afec23640cce5016685dbb2d23571a99caa4474",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_referencing",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "referencing-0.37.0-pyhcf101f3_0",
        sha256 = "0577eedfb347ff94d0f2fa6c052c502989b028216996b45c7f21236f25864414",
        exclude = ["site-packages/referencing/tests"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_requests",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "requests-2.34.2-pyhcf101f3_0",
        sha256 = "1715246b19c9f85ee022933b4845f2fc14ac9184981b7b7d9b728bec8e9588da",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_requests_oauthlib",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "requests-oauthlib-2.0.0-pyhd8ed1ab_1",
        sha256 = "75ef0072ae6691f5ca9709fe6a2570b98177b49d0231a6749ac4e610da934cab",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_rpds_py",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "rpds-py-2026.9.1-py312hc767a74_0",
        sha256 = "92e00a1a6998f011c14fc5f9a76e8d4597dae1c1adaa7fb7f731f38ff8e1c00b",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_s2n",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "s2n-1.7.7-ha5dc4ae_0",
        sha256 = "5b63ee4e79eaea5a1c379d8aaa51281549c4815208e04daa62777c5c288e4e01",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_s3fs",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "s3fs-2026.9.0-pyhd8ed1ab_0",
        sha256 = "5309805159356f54f94fc7993a516340a0e212415a63da8286e0af20d96bfec9",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_s3transfer",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "s3transfer-0.19.3-pyh5ded981_0",
        sha256 = "13fae642d1772b966308730bf750396cd18da04343c43ca6fe184076955e3536",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_scikit_image",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "scikit-image-0.26.0-np2py312h4ae17e4_0",
        sha256 = "581a2228e6963b0707562f519ff68d6c97fad44711af56d3dbeb4a7377939cce",
        patch_args = ["-p1"],
        patches = ["@cellranger//third-party/conda:scikit-image-0.26.0-nocache.patch"],
        exclude = [
            "lib/python*/site-packages/skimage/data/__pycache__/_fetchers.cpython-*.pyc",
            "lib/python*/site-packages/skimage/*/tests",
            "lib/python*/site-packages/skimage/*/*/tests",
        ],
        exclude_deps = ["_openmp_mutex"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_scikit_learn",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "scikit-learn-1.9.1-np2py312h91ec553_1",
        sha256 = "90861e7f903ad48a25a8f5d0d4a74b010b517c47026ca32fe385e833542a1055",
        exclude = [
            "lib/python*/site-packages/sklearn/*/*/tests",
            "lib/python*/site-packages/sklearn/*/tests",
            "lib/python*/site-packages/sklearn/tests",
        ],
        archive_type = "conda",
        exclude_deps = ["_openmp_mutex"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_scipy",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "scipy-1.18.1-py312h106c528_2",
        sha256 = "44127a4dc06a4cfb8fc888196363becfb2fe09fa1f3660f86a61b218f3c45107",
        exclude = [
            "lib/python*/site-packages/scipy/linalg/src/id_dist/doc",
            "lib/python*/site-packages/scipy/*/*/*/*/tests",
            "lib/python*/site-packages/scipy/*/*/*/tests",
            "lib/python*/site-packages/scipy/*/*/tests",
            "lib/python*/site-packages/scipy/*/tests",
        ],
        archive_type = "conda",
        exclude_deps = ["libgfortran"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_setuptools",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "setuptools-84.2.1-pyhe730653_0",
        sha256 = "17add609d1a31c874e39a03935072be59bcafb06d42383eceabea746d12e6025",
        exclude = [
            "lib/python*/site-packages/setuptools/command/launcher manifest.xml",
            "lib/python*/site-packages/setuptools/script (dev).tmpl",
            "lib/python*/site-packages/setuptools/*.exe",
            "lib/python*/site-packages/pkg_resources/tests",
            "site-packages/setuptools/command/launcher manifest.xml",
            "site-packages/setuptools/script (dev).tmpl",
            "site-packages/setuptools/*.exe",
            "site-packages/pkg_resources/tests",
        ],
        patch_args = ["-p1"],
        patches = ["@cellranger//third-party/conda:setuptools-71.0.4-rename.patch"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_six",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "six-1.17.0-pyhe01879c_1",
        sha256 = "458227f759d5e3fcec5d9b7acce54e10c9e1f4f4b7ec978f3bfd54ce4ee9853d",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_snappy",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "snappy-1.2.2-h34e00bb_2",
        sha256 = "8635d10c7f127808b09c0c8e77b21a255829e0934e49326548c949f7e0551f09",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_statsmodels",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "statsmodels-0.15.0-np2py312h32d774f_2",
        sha256 = "c886a3c8257862ed49a931576a7b924185105ffe69e83e1d64a7c9dcb646c9cc",
        exclude = [
            "lib/python*/site-packages/statsmodels/*/tests",
            "lib/python*/site-packages/statsmodels/*/*/tests",
            "lib/python*/site-packages/statsmodels/*/*/*/tests",
            "lib/python*/site-packages/statsmodels/tests",
            "lib/python*/site-packages/statsmodels/sandbox/distributions/examples",
        ],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_tbb",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "tbb-2021.13.0-h7148c6a_8",
        sha256 = "2988dc735291efb8fcb6ddcac87df8a3424ae2b337cb2c7cd920c7c2f6d43d50",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_tbb_devel",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "tbb-devel-2021.13.0-h604052c_8",
        sha256 = "d24487e2572dc624ea9031dfc8c0f1736e5215d4ee4dc270f3d7a300aea08a23",
        archive_type = "conda",
        exclude = ["share/doc"],
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_threadpoolctl",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "threadpoolctl-3.7.0-pyhc455866_0",
        sha256 = "a32d17fe979e59fe1295875b5d4f0431a76dfbbfcee5b01e657a8aa3c4a1b5d1",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_tifffile",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "tifffile-2026.10.15-pyhc364b38_0",
        sha256 = "74205e597f33d5aa55dc535481cff7d7341b8026c1698be0d0c62f1e7c42110f",
        exclude_deps = ["imagecodecs"],
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_tk",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "tk-8.6.13-noxft_h1df4ec4_4",
        sha256 = "a1a241d172c1ccab067ba245206dd048bc3c2d1b84504b53c9468e99adfc16a1",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_typing_extensions",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "typing_extensions-4.16.0-pyhcf101f3_0",
        sha256 = "2d888f90af0686044882c74193ec80a90ec1943145d94a7b1b048958acda1848",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_tzdata",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "tzdata-2026e-h5d301ff_0",
        sha256 = "2b7ca858879f183ce2dcc65b300f48a0133d5430550f35b23d80d405a0788dbf",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_tzlocal",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "tzlocal-5.4.5-pyhfa0c392_0",
        sha256 = "bbffdc66892e25d4ada9a124eb369ab10f249c0c2f03ca10d2e2a45516a7118f",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_urllib3",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "urllib3-2.8.0-pyhd8ed1ab_0",
        sha256 = "c5511c190ab55168ca412f3c54592fbf677ae6250784cb72b227a7cf3f538f7d",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_vine",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "vine-5.1.0-pyhd8ed1ab_1",
        sha256 = "a29620ff2ea4c003b5ba040eb2f3f6183cabfc1c74b03c9feadf89fa79718a03",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_wcwidth",
        base_urls = [
            "https://conda.anaconda.org/conda-forge/noarch",
            "https://conda.anaconda.org/conda-forge/linux-64",
        ],
        dist_name = "wcwidth-0.9.4-py311hd139983_0",
        sha256 = "60fdf9b2819993a285fd5b217e179efbb1e2e63d9464c642a2519fc98c546317",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_werkzeug",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "werkzeug-3.1.9-pyh5ded981_0",
        sha256 = "9bb5c06955efec7a5801bb39a06896f22026c39d845b9fc8ade15e6861ef9284",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_wrapt",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "wrapt-2.5.2-py312h1b36aeb_0",
        sha256 = "f145b43081a258a132bef14c4faeccbb1a0333c7a6771315da80c9628c8c4c76",
        exclude = ["lib/python*/__pycache__/_sysconfigdata*.pyc"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_xorg_libice",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "xorg-libice-1.1.2-h280c20c_0",
        sha256 = "49b532d1df875c6749d9078b56a76f3f5db49a5abe0ca620b593ed474ef0ebf1",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_xorg_libsm",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "xorg-libsm-1.2.6-h0d788c3_1",
        sha256 = "ef907caee0665cf3b0f775602cc50e388e3bade8ce22ecade0873ff26604b2fd",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_xorg_libx11",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "xorg-libx11-1.8.14-hb83e432_0",
        sha256 = "1815dc9900bf3a4678caeb343bccbbc74cd5e5a5ff3f6e0a2c01c5e19cd9d30b",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_xorg_libxau",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "xorg-libxau-1.0.12-h7cc23a3_2",
        sha256 = "3ec065b94554dc48a4ca582a960a5484bc166b26e83ce0954653e08d17e8bd53",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_xorg_libxdmcp",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "xorg-libxdmcp-1.1.5-h7cc23a3_2",
        sha256 = "8a095df9bc1d2e50f2504ce8858a047ae29ea634aad6cc0b43298c63361da6d9",
        conda_repo = name,
        archive_type = "conda",
    )
    conda_package_repository(
        name = "conda_package_xorg_libxext",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "xorg-libxext-1.3.7-h7cc23a3_1",
        sha256 = "aa9bbe8b278aacc194e280ff5037f9f9a1f2c5b33ed97de8e7f01cfbe90dda43",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_xorg_libxrender",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "xorg-libxrender-0.9.13-h7cc23a3_0",
        sha256 = "008d610d6ec1d021ad678024afd5dcf534ff84d9c1e9d2877ff36d112c89896f",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_xz",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "xz-5.8.3-ha02ee65_1",
        sha256 = "547b2392d8f7b76efd4a0970946f6da2a1136ad5fe3dc936af81e02eb7181076",
        licenses = ["@rules_license//licenses/spdx:LGPL-2.1"],
        exclude = ["bin/*cmp", "bin/*diff", "bin/*grep", "bin/*less", "bin/*more", "share"],
        conda_repo = name,
        archive_type = "conda",
        exclude_deps = ["xz-gpl-tools"],
    )
    conda_package_repository(
        name = "conda_package_xz_tools",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "xz-tools-5.8.3-hb03c661_1",
        sha256 = "c74fa3eddd3ea648456517948f85068d8a07acad7752fd83c7e95b6cebb7114a",
        exclude = ["share"],
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_yarl",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "yarl-1.25.1-py312hfd18d64_0",
        sha256 = "56cee1531e3d0a0a61bfc78a87ea294b7b9cb720221a99f274732fd863b983e6",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_zipp",
        base_urls = ["https://conda.anaconda.org/conda-forge/noarch"],
        dist_name = "zipp-4.1.2-pyh5ded981_0",
        sha256 = "4e5c50cf5ecc00d83a20b987c52d49b78fa96026437ab09b11f4b7c46b7fc061",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_zlib",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "zlib-1.3.2-h25fd6f3_3",
        sha256 = "16080a1c7724f7d25727cdc23c7658e0cec2db52448c1dc0c33467ee2c6e1c62",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_zlib_ng",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "zlib-ng-2.3.3-hce19668_1",
        sha256 = "8b786bb4380fa69a718b08a400040b865bc9207eda337e0a1955717c3c3a9403",
        archive_type = "conda",
        conda_repo = name,
    )
    conda_package_repository(
        name = "conda_package_zstd",
        base_urls = ["https://conda.anaconda.org/conda-forge/linux-64"],
        dist_name = "zstd-1.5.7-hb78ec9c_7",
        sha256 = "47d682b9f6d6ec9eb1a6e6c3e75ea6273e899e78fb7fc59f81d39745009fbc60",
        exclude = ["share/man"],
        licenses = ["@rules_license//licenses/spdx:BSD-3-Clause"],
        archive_type = "conda",
        conda_repo = name,
    )
    anaconda_repository(
        name = name,
        conda_packages = [
            "_python_abi3_support",
            "adlfs",
            "aiobotocore",
            "aiohappyeyeballs",
            "aiohttp",
            "aioitertools",
            "aiosignal",
            "altair",
            "amqp",
            "attrs",
            "billiard",
            "biopython",
            "blinker",
            "blosc",
            "boto3",
            "botocore",
            "bzip2",
            "cached_property",
            "cairo",
            "celery",
            "certifi",
            "cffi",
            "click",
            "cloudpickle",
            "cpython",
            "cryptography",
            "cython",
            "decorator",
            "eigen",
            "exceptiongroup",
            "flask",
            "fontconfig",
            "formulaic",
            "frozenlist",
            "fsspec",
            "gcsfs",
            "grpcio",
            "h2",
            "h5py",
            "hdf5",
            "hpack",
            "htslib",
            "hyperframe",
            "icu",
            "idna",
            "imageio",
            "interface_meta",
            "isodate",
            "itsdangerous",
            "jinja2",
            "jmespath",
            "joblib",
            "jsonschema",
            "keyutils",
            "kombu",
            "krb5",
            "lcms2",
            "lerc",
            "libabseil",
            "libaec",
            "libblas",
            "libcblas",
            "libcrc32c",
            "libcurl",
            "libdeflate",
            "libedit",
            "libev",
            "libexpat",
            "libffi",
            "libfreetype",
            "libfreetype6",
            "libgcc",
            "libgfortran5",
            "libgirepository",
            "libglib",
            "libgrpc",
            "libhwloc",
            "libiconv",
            "liblapack",
            "liblzma",
            "libnghttp2",
            "libnsl",
            "libpng",
            "libprotobuf",
            "libpsl",
            "libpython",
            "libsecret",
            "libsqlite",
            "libssh2",
            "libstdcxx",
            "libtiff",
            "libuuid",
            "libxcb",
            "libxcrypt",
            "libxml2",
            "libzlib",
            "lz4",
            "markupsafe",
            "mkl",
            "msal",
            "msal_extensions",
            "multidict",
            "narwhals",
            "ncurses",
            "networkx",
            "numexpr",
            "numpy",
            "oauthlib",
            "onnxruntime",
            "openjpeg",
            "openssl",
            "packaging",
            "pandas",
            "patsy",
            "pcre2",
            "pillow",
            "pixman",
            "plotly",
            "polars",
            "portalocker",
            "propcache",
            "protobuf",
            "pyasn1",
            "pycairo",
            "pycparser",
            "pycurl",
            "pyfaidx",
            "pygobject",
            "pyjwt",
            "pysam",
            "pysocks",
            "pytables",
            "python",
            "python_abi",
            "pytz",
            "pyu2f",
            "pyvcf3",
            "re2",
            "referencing",
            "requests",
            "s2n",
            "s3fs",
            "s3transfer",
            "scipy",
            "setuptools",
            "six",
            "snappy",
            "statsmodels",
            "tbb",
            "threadpoolctl",
            "tifffile",
            "tk",
            "typing_extensions",
            "tzdata",
            "tzlocal",
            "urllib3",
            "vine",
            "wcwidth",
            "werkzeug",
            "wrapt",
            "xz",
            "yarl",
            "zipp",
            "zlib",
            "zstd",
            "pyarrow",
        ],
        executable_packages = [
            "black",
            "coverage",
            "cython",
            "fastcat",
            "ipython",
            "jupyterlab",
            "notebook",
            "python",
            "ruff",
            "shellcheck",
        ],
        aliases = {
            "bh_sne_3d": "tsne",
            "bh_sne": "tsne",
            "cached-property": "cached_property",
            "Bio": "biopython",
            "edlib": "python-edlib",
            "importlib_metadata": "importlib-metadata",
            "lazy_loader": "lazy-loader",
            "matplotlib": "matplotlib-base",
            "melting": "melt",
            "MOODS": "moods",
            "numpy-base": "numpy",
            "numpy_base": "numpy",
            "parasail": "parasail-python",
            "pigeon": "pbpigeon",
            "skera": "pbskera",
            "PIL": "pillow",
            "primer3": "primer3-py",
            "progressbar": "progressbar2",
            "prompt_toolkit": "prompt-toolkit",
            "pyBigWig": "pybigwig",
            "SimpleITK": "simpleitk",
            "skimage": "scikit-image",
            "sklearn": "scikit-learn",
            "tables": "pytables",
            "typing-extensions": "typing_extensions",
            "umap": "umap-learn",
        },
        py_version = 3,
    )
    native.register_toolchains("@{}//:python_toolchain".format(name))
