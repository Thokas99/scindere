//! Constants translated from velocyto/constants.py

/// Bitmask flags for alignment overlap classification
pub const MATCH_INSIDE: u8 = 1;
/// Bitmask flags for alignment overlap classification
pub const MATCH_OVER5END: u8 = 2;
/// Bitmask flags for alignment overlap classification
pub const MATCH_OVER3END: u8 = 4;

/// Minimum flanking bases required for exon-intron overlap to be considered spanning
pub const MIN_FLANK: i64 = 5;
/// Tolerance (bp) for small indels in alignment matching
pub const PATCH_INDELS: i64 = 3;
/// Inaccuracy tolerance (bp) for splice junction matching
pub const SPLIC_INACUR: i64 = 6;

pub const LONGEST_INTRON_ALLOWED: i64 = 1_000_000;
pub const BAM_COMPRESSION: u32 = 7;

/// Length of placeholder random UMI added when -U flag is set (complexity = 36 per unit length)
pub const PLACEHOLDER_UMI_LEN: usize = 12;
