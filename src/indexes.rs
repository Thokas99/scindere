//! Translated from velocyto/indexes.py

use crate::compact_evidence::CompactSegmentMatch;
use crate::constants::{MATCH_INSIDE, MATCH_OVER3END, MATCH_OVER5END, MIN_FLANK};
use crate::feature::Feature; // used in ivls Vec<Feature> and mark_overlapping_ivls
use crate::read::Read;
use crate::segment_match::SegmentMatch;
use crate::transcript_model::TranscriptModel;
use std::collections::HashMap;

pub struct FeatureIndex {
    pub ivls: Vec<Feature>,
    pub iidx: usize,
    pub maxiidx: usize,
    /// Running maximum of interval ends, to jump a cursor over a gap without a walk.
    max_end: Vec<i64>,
}

impl FeatureIndex {
    /// Creates a FeatureIndex from a list of Feature objects. Sorts the intervals on construction.
    pub fn new(mut ivls: Vec<Feature>) -> Self {
        ivls.sort();
        let maxiidx = if ivls.is_empty() { 0 } else { ivls.len() - 1 };
        let max_end = ivls
            .iter()
            .scan(i64::MIN, |max, ivl| {
                *max = ivl.end.max(*max);
                Some(*max)
            })
            .collect();
        FeatureIndex {
            ivls,
            iidx: 0,
            maxiidx,
            max_end,
        }
    }

    /// Advances a cursor past the intervals that end before the read starts.
    fn seek(&self, cursor: &mut usize, read: &Read) {
        if self.ivls[*cursor].ends_upstream_of(read) {
            // jump the gap: walking it costs one pass over the annotation per barcode
            let first = self.max_end.partition_point(|&end| end < read.pos);
            *cursor = (*cursor).max(first.min(self.maxiidx));
            while *cursor < self.maxiidx && self.ivls[*cursor].ends_upstream_of(read) {
                *cursor += 1;
            }
        }
    }

    /// Returns true while there are still intervals to scan (iidx < maxiidx).
    pub fn last_interval_not_reached(&self) -> bool {
        self.iidx < self.maxiidx
    }

    /// Resets the current feature pointer back to the first feature (iidx = 0).
    pub fn reset(&mut self) {
        self.iidx = 0;
    }

    /// Returns true if all segments are MATCH_INSIDE some interval.
    pub fn has_ivls_enclosing(&mut self, read: &Read) -> bool {
        let mut cursor = self.iidx;
        let result = self.has_ivls_enclosing_with_cursor(&mut cursor, read);
        self.iidx = cursor;
        result
    }

    pub(crate) fn has_ivls_enclosing_with_cursor(&self, cursor: &mut usize, read: &Read) -> bool {
        if self.ivls.is_empty() {
            return false;
        }

        self.seek(cursor, read);

        for segment in &read.segments {
            let mut segment_matchtype: u8 = 0;
            let mut i = *cursor;
            while i < self.ivls.len() && self.ivls[i].doesnt_start_after(*segment) {
                let mut matchtype: u8 = 0;
                if self.ivls[i].contains(*segment, MIN_FLANK) {
                    matchtype = MATCH_INSIDE;
                }
                if self.ivls[i].start_overlaps_with_part_of(*segment, MIN_FLANK) {
                    matchtype |= MATCH_OVER5END;
                }
                if self.ivls[i].end_overlaps_with_part_of(*segment, MIN_FLANK) {
                    matchtype |= MATCH_OVER3END;
                }
                segment_matchtype |= matchtype;
                i += 1;
            }
            // If segment_matchtype ^ MATCH_INSIDE is nonzero, segment is not purely inside
            if segment_matchtype ^ MATCH_INSIDE != 0 {
                return false;
            }
        }
        true
    }

    /// Mark intronic features is_validated = true if a splicing read spans the intron-exon boundary.
    pub fn mark_overlapping_ivls(&mut self, read: &Read, tms: &[TranscriptModel]) {
        if self.ivls.is_empty() {
            return;
        }

        while self.last_interval_not_reached() && self.ivls[self.iidx].ends_upstream_of(read) {
            self.iidx += 1;
        }

        for (_n_seg, segment) in read.segments.iter().enumerate() {
            let mut i = self.iidx;
            while i < self.ivls.len() && self.ivls[i].doesnt_start_after(*segment) {
                if self.ivls[i].kind == b'i' {
                    // Check end_overlaps_with_part_of: intron end overlaps segment -> downstream exon
                    let end_overlaps = self.ivls[i].end_overlaps_with_part_of(*segment, MIN_FLANK);
                    let start_overlaps =
                        self.ivls[i].start_overlaps_with_part_of(*segment, MIN_FLANK);

                    if end_overlaps {
                        // get downstream exon from transcript model
                        if let Some(tm_idx) = self.ivls[i].transcript_model_idx {
                            if tm_idx < tms.len() {
                                let tm = &tms[tm_idx];
                                let ds_idx = self.ivls[i].get_downstream_exon_idx(tm);
                                if ds_idx < tm.list_features.len() {
                                    let downstream_exon = &tm.list_features[ds_idx];
                                    if downstream_exon
                                        .start_overlaps_with_part_of(*segment, MIN_FLANK)
                                    {
                                        self.ivls[i].is_validated = true;
                                    }
                                }
                            }
                        }
                    }
                    if start_overlaps {
                        // get upstream exon from transcript model
                        if let Some(tm_idx) = self.ivls[i].transcript_model_idx {
                            if tm_idx < tms.len() {
                                let tm = &tms[tm_idx];
                                let us_idx = self.ivls[i].get_upstream_exon_idx(tm);
                                if us_idx < tm.list_features.len() {
                                    let upstream_exon = &tm.list_features[us_idx];
                                    if upstream_exon.end_overlaps_with_part_of(*segment, MIN_FLANK)
                                    {
                                        self.ivls[i].is_validated = true;
                                    }
                                }
                            }
                        }
                    }
                } else if self.ivls[i].kind != b'e' {
                    panic!(
                        "Unrecognized type of genomic feature '{}'",
                        self.ivls[i].kind as char
                    );
                }
                i += 1;
            }
        }
    }

    /// Find overlapping intervals and return a mapping record keyed by transcript_model_idx.
    /// Post-processes: keep only max-segment-count TMs, then remove any where a SKIP doesn't make sense.
    pub fn find_overlapping_ivls(&mut self, read: &Read) -> HashMap<usize, Vec<SegmentMatch>> {
        let mut mapping_record: HashMap<usize, Vec<SegmentMatch>> = HashMap::new();
        for matched in self.find_overlapping_ivls_compact(read) {
            mapping_record
                .entry(
                    matched
                        .feature
                        .transcript_model_idx
                        .expect("overlap evidence has a transcript model"),
                )
                .or_default()
                .push(matched);
        }
        mapping_record
    }

    /// Return sorted, flat overlap evidence after the shared transcript filters.
    pub(crate) fn find_overlapping_ivls_compact(
        &mut self,
        read: &Read,
    ) -> Vec<CompactSegmentMatch> {
        let mut cursor = self.iidx;
        let result = self.find_overlapping_ivls_compact_with_cursor(&mut cursor, read);
        self.iidx = cursor;
        result
    }

    pub(crate) fn find_overlapping_ivls_compact_with_cursor(
        &self,
        cursor: &mut usize,
        read: &Read,
    ) -> Vec<CompactSegmentMatch> {
        if self.ivls.is_empty() {
            return Vec::new();
        }

        self.seek(cursor, read);

        // (transcript, interval, segment): small tuples until the survivors are known
        let mut hits: Vec<(usize, usize, (i64, i64))> = Vec::new();
        for segment in read.segments.iter() {
            let mut i = *cursor;
            while i < self.ivls.len() && self.ivls[i].doesnt_start_after(*segment) {
                let seg_len = segment.1 - segment.0;
                if self.ivls[i].intersects(*segment, MIN_FLANK) && seg_len > MIN_FLANK {
                    if let Some(transcript_idx) = self.ivls[i].transcript_model_idx {
                        hits.push((transcript_idx, i, *segment));
                    }
                }
                i += 1;
            }
        }

        // stable: hits of one transcript stay in segment, then interval order
        hits.sort_by_key(|hit| hit.0);
        let spliced = read.is_spliced();
        // A spliced alignment cannot overlap an intron of the transcript it comes from
        // (as in STARsolo); drop those first so they cannot win on the number of hits.
        let transcripts = || {
            hits.chunk_by(|a, b| a.0 == b.0)
                .filter(|run| !(spliced && run.iter().any(|&(_, i, _)| self.ivls[i].kind == b'i')))
        };
        // Keep the transcripts that explain the most aligned bases. Counting hits instead
        // (velocyto) lets one that splits a block into exon + intron beat a plain exon.
        let explained = |run: &[(usize, usize, (i64, i64))]| -> i64 {
            run.iter()
                .map(|&(_, i, (start, end))| {
                    end.min(self.ivls[i].end) - start.max(self.ivls[i].start) + 1
                })
                .sum()
        };
        // Overhangs up to MIN_FLANK are not hits, so allow that much.
        let best = transcripts().map(explained).max().unwrap_or(0);
        let mut mapping_record = Vec::with_capacity(hits.len());
        for run in transcripts().filter(|run| {
            explained(run) + MIN_FLANK >= best
                && run.iter().all(|&(_, i, segment)| {
                    SegmentMatch::skip_makes_sense_for(segment, spliced, &self.ivls[i])
                })
        }) {
            mapping_record.extend(run.iter().map(|&(_, i, segment)| {
                SegmentMatch::new(segment, i, spliced, self.ivls[i].clone())
            }));
        }
        mapping_record
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::feature::Feature;
    use crate::read::Read;

    fn make_read(pos: i64, segments: Vec<(i64, i64)>, spliced: bool) -> Read {
        Read::new(
            "bc1".to_string(),
            "umi1".to_string(),
            String::new(),
            "chr1".to_string(),
            '+',
            pos,
            segments,
            None,
            None,
            spliced,
        )
    }

    #[test]
    fn test_feature_index_has_ivls_enclosing() {
        let f1 = Feature::new(100, 500, b'e', 1, Some(0));
        let f2 = Feature::new(600, 800, b'e', 2, Some(0));
        let mut fidx = FeatureIndex::new(vec![f1, f2]);

        // Segment fully inside f1 (200-300 within 100-500): should return true
        let read_inside = make_read(200, vec![(200, 300)], false);
        assert!(fidx.has_ivls_enclosing(&read_inside));

        fidx.reset();
        // Segment outside both features: should return false
        let read_outside = make_read(900, vec![(900, 1000)], false);
        assert!(!fidx.has_ivls_enclosing(&read_outside));
    }

    #[test]
    fn the_last_interval_is_matched() {
        let mut fidx = FeatureIndex::new(vec![Feature::new(100, 500, b'e', 1, Some(0))]);
        let read = make_read(200, vec![(200, 300)], false);
        assert!(fidx.has_ivls_enclosing(&read));
        assert_eq!(fidx.find_overlapping_ivls(&read).len(), 1);
    }

    #[test]
    fn test_feature_index_find_overlapping_ivls_empty() {
        let mut fidx = FeatureIndex::new(vec![]);
        let read = make_read(100, vec![(100, 200)], false);
        let result = fidx.find_overlapping_ivls(&read);
        assert!(result.is_empty());
    }

    #[test]
    fn compact_overlap_matches_public_output_and_rejects_invalid_splice() {
        let features = vec![
            Feature::new(100, 200, b'e', 1, Some(3)),
            Feature::new(105, 195, b'i', 1, Some(1)),
            Feature::new(210, 310, b'e', 2, Some(3)),
            Feature::new(300, 400, b'e', 3, Some(3)),
            Feature::new(1000, 1100, b'e', 3, None),
        ];
        let read = make_read(120, vec![(120, 150), (220, 250)], false);
        let mut public_index = FeatureIndex::new(features.clone());
        let public = public_index.find_overlapping_ivls(&read);
        let mut compact_index = FeatureIndex::new(features.clone());
        let compact = compact_index.find_overlapping_ivls_compact(&read);

        assert_eq!(public.len(), 1);
        assert_eq!(public[&3].len(), 2);
        assert_eq!(compact.len(), 2);
        for (compact_match, public_match) in compact.iter().zip(&public[&3]) {
            assert_eq!(compact_match.feature.transcript_model_idx, Some(3));
            assert_eq!(compact_match.segment, public_match.segment);
            assert_eq!(compact_match.feature_idx, public_match.feature_idx);
            assert_eq!(compact_match.is_spliced, public_match.is_spliced);
            assert_eq!(compact_match.feature.start, public_match.feature.start);
            assert_eq!(compact_match.feature.end, public_match.feature.end);
            assert_eq!(compact_match.feature.kind, public_match.feature.kind);
            assert_eq!(compact_match.feature.exin_no, public_match.feature.exin_no);
        }

        let invalid_splice = make_read(120, vec![(120, 150), (300, 340)], true);
        let mut public_index = FeatureIndex::new(features.clone());
        assert!(public_index
            .find_overlapping_ivls(&invalid_splice)
            .is_empty());
        let mut compact_index = FeatureIndex::new(features);
        assert!(compact_index
            .find_overlapping_ivls_compact(&invalid_splice)
            .is_empty());
    }

    #[test]
    fn seek_stops_where_a_walk_would() {
        let spans = [
            (1, 900),
            (5, 10),
            (20, 30),
            (25, 950),
            (960, 970),
            (980, 990),
        ];
        let fidx = FeatureIndex::new(
            spans
                .iter()
                .map(|&(start, end)| Feature::new(start, end, b'e', 1, Some(0)))
                .collect(),
        );
        let (mut walked, mut kept) = (0, 0);
        for pos in 0..1000 {
            let read = make_read(pos, vec![(pos, pos + 10)], false);
            while walked < fidx.maxiidx && fidx.ivls[walked].ends_upstream_of(&read) {
                walked += 1;
            }
            let mut fresh = 0;
            fidx.seek(&mut fresh, &read);
            fidx.seek(&mut kept, &read);
            assert_eq!((fresh, kept), (walked, walked), "pos {pos}");
        }
    }

    #[test]
    fn test_feature_index_scan_not_terminated() {
        let f1 = Feature::new(100, 200, b'e', 1, Some(0));
        let f2 = Feature::new(300, 400, b'e', 2, Some(0));
        let fidx = FeatureIndex::new(vec![f1, f2]);
        assert!(fidx.last_interval_not_reached()); // iidx=0, maxiidx=1
    }
}
