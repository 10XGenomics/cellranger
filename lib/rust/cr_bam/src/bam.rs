//! BAM record utilities.

use crate::bam_tags::{
    EXTRA_FLAGS_TAG, ExtraFlags, FEATURE_IDS_TAG, PROC_BC_SEQ_TAG, PROC_UMI_SEQ_TAG,
    RAW_BARCODE_SEQ_TAG, RAW_UMI_SEQ_TAG, SPATIAL_BC_TAG,
};
use crate::constants::{ALN_BC_DISK_CHUNK_SZ, ALN_BC_GIB};
use barcode::{Barcode, BarcodeContent};
use metric::TxHasher;
use rust_htslib::bam::Read;
use rust_htslib::bam::record::{Aux, Record};
use serde::{Deserialize, Serialize};
use shardio::{ShardReader, SortKey};
use std::borrow::Cow;
use std::hash::Hash;
use umi::UmiSeq;

// a gibibyte is 1024**3 bytes

/* BAM */

/// Extension trait for BAM auxiliary data.
pub trait AuxExt {
    /// Get the value as an integer.
    fn integer(&self) -> i32;
    /// Get the value as a string.
    fn str(&self) -> &str;
    /// Get the value as bytes.
    fn str_bytes(&self) -> &[u8] {
        self.str().as_bytes()
    }
}

impl AuxExt for Aux<'_> {
    fn integer(&self) -> i32 {
        // From the spec: <https://samtools.github.io/hts-specs/SAMv1.pdf>
        // While all single (i.e., non-array) integer types are stored in SAM
        // as 'i', in BAM any of 'cCsSiI' may be used together with the
        // correspondingly-sized binary integer value, chosen according to
        // the field value's magnitude
        //
        // So the type we set need not be equal to the type we read :/
        match self {
            Aux::I8(i) => *i as i32,
            Aux::U8(i) => *i as i32,
            Aux::I16(i) => *i as i32,
            Aux::U16(i) => *i as i32,
            Aux::I32(i) => *i,
            Aux::U32(i) => *i as i32,
            a => panic!("Expected integer, got {a:?}"),
        }
    }
    fn str(&self) -> &str {
        match self {
            Aux::String(s) => s,
            a => panic!("Expected Aux::String, got {a:?}"),
        }
    }
}

/// Extension trait for Cell Ranger BAM record operations.
pub trait CrRecord {
    /// Get the raw barcode content.
    fn raw_barcode(&self) -> Option<BarcodeContent>;
    /// Get the processed barcode.
    fn processed_barcode(&self, is_visium_hd: bool) -> Option<Barcode>;

    /// Get the raw UMI sequence.
    fn raw_umi(&self) -> Option<UmiSeq>;
    /// Get the processed UMI sequence.
    fn processed_umi(&self) -> Option<UmiSeq>;
    /// Check if this record represents a UMI count.
    fn is_umi_count(&self) -> bool;

    /// Get the Cell Ranger extra flags.
    fn cr_extra_flags(&self) -> ExtraFlags;
    /// Check if this record is a duplicate candidate.
    fn is_dup_candidate(&self) -> bool;
}

impl CrRecord for Record {
    fn raw_barcode(&self) -> Option<BarcodeContent> {
        self.aux(RAW_BARCODE_SEQ_TAG)
            .map(|x| {
                x.str()
                    .parse::<BarcodeContent>()
                    .unwrap_or_else(|e| panic!("Invalid raw barcode {}: {e}", x.str()))
            })
            .ok()
    }

    fn processed_barcode(&self, is_visium_hd: bool) -> Option<Barcode> {
        if is_visium_hd {
            self.aux(SPATIAL_BC_TAG)
                .map(|x| Barcode::from_bytes(x.str_bytes()).unwrap())
                .ok()
        } else {
            self.aux(PROC_BC_SEQ_TAG)
                .map(|x| Barcode::from_bytes(x.str_bytes()).unwrap())
                .ok()
        }
    }
    fn raw_umi(&self) -> Option<UmiSeq> {
        self.aux(RAW_UMI_SEQ_TAG)
            .map(|x| UmiSeq::from_bytes(x.str_bytes()))
            .ok()
    }

    fn processed_umi(&self) -> Option<UmiSeq> {
        self.aux(PROC_UMI_SEQ_TAG)
            .map(|x| UmiSeq::from_bytes(x.str_bytes()))
            .ok()
    }

    fn is_umi_count(&self) -> bool {
        self.cr_extra_flags().intersects(ExtraFlags::UMI_COUNT)
    }

    /// Get an alignment record's extra flags
    fn cr_extra_flags(&self) -> ExtraFlags {
        self.aux(EXTRA_FLAGS_TAG).map_or_else(
            |_| ExtraFlags::default(),
            |x| ExtraFlags::from_bits_truncate(x.integer() as u32),
        )
    }

    /// Return true if a read should be considered for PCR-duplicate marking
    fn is_dup_candidate(&self) -> bool {
        let is_primary_alignment = !self.is_secondary();
        let extra_flags = self.cr_extra_flags();

        let is_conf_mapped = extra_flags.intersects(ExtraFlags::CONF_FEATURE)
            || extra_flags.intersects(ExtraFlags::CONF_MAPPED);
        is_primary_alignment && is_conf_mapped
    }
}

/// Marker trait to sort BAM records by their position, used for ShardIO
pub struct BamPosSort;

fn hash32<T: Hash + ?Sized>(v: &T) -> u32 {
    let h = TxHasher::hash(v);
    let mask = u32::MAX as u64;
    (h & mask) as u32 ^ ((h >> 32) & mask) as u32
}

/// Sort key to use for BAM Records.
#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct BamPosSortKey {
    /// Target ID; set to (-1 as u32) for unmapped reads.
    pub target_id: u32,
    /// Position.
    pub position: i64,
    /// true if the read is not mapped.
    pub is_unmapped: bool,
    /// hash of the read name, generated using TxHasher.
    pub read_name_hash: u64,
    /// hash of the cigar string, reduced to 32 bits.
    pub cigar_hash: u32,
    /// The verbatim BAM flags.
    pub flags: u16,
}

/// Return true if this BAM record is not mapped to the genome and does not contain the field FEATURE_IDS_TAG.
pub fn is_unmapped_to_any(rec: &Record) -> bool {
    rec.is_unmapped() && rec.aux(FEATURE_IDS_TAG).is_err()
}

impl SortKey<Record> for BamPosSort {
    type Key = BamPosSortKey;

    fn sort_key(rec: &Record) -> Cow<'_, Self::Key> {
        Cow::Owned(BamPosSortKey {
            target_id: rec.tid() as u32,
            position: rec.pos(),
            // We parse unmapped reads in REPORT_UNMAPPED_READS_PD stage downstream
            // This allows us to avoid decompresssing blocks of reads that
            // are mapped to the genome or feature barcodes.
            is_unmapped: is_unmapped_to_any(rec),
            read_name_hash: TxHasher::hash(rec.qname()),
            cigar_hash: hash32(rec.raw_cigar()),
            flags: rec.flags(),
        })
    }
}

/// Return the estimated memory usage in GiB of reading this shard range.
pub fn estimate_memory_for_range_gib(
    range: &shardio::Range<<BamPosSort as SortKey<Record>>::Key>,
    reader: &ShardReader<Record, BamPosSort>,
) -> f64 {
    // shard iter + 1KB record
    let n_blocks = (reader.est_len_range(range) as f64 / ALN_BC_DISK_CHUNK_SZ as f64).ceil();
    (reader.shard_iter_size() + 1_024) as f64 * n_blocks / ALN_BC_GIB
}

/// Extension trait for `rust_htslib::bam::Reader`.
pub trait BamReaderExt {
    /// Return an iterator over the records of this reader, which it owns.
    /// Unlike `Reader::records`, the iterator does not borrow the reader.
    fn into_records(self) -> impl Iterator<Item = rust_htslib::errors::Result<Record>>;
}

impl BamReaderExt for rust_htslib::bam::Reader {
    fn into_records(mut self) -> impl Iterator<Item = rust_htslib::errors::Result<Record>> {
        std::iter::from_fn(move || {
            let mut record = Record::new();
            match self.read(&mut record)? {
                Ok(()) => Some(Ok(record)),
                Err(err) => Some(Err(err)),
            }
        })
    }
}
