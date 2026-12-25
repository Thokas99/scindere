use std::{
    collections::HashMap,
    fs,
    path::{Component, Path, PathBuf},
};

const MIB: u64 = 1024 * 1024;
const FALLBACK_BYTES: u64 = 512 * MIB;
const RESERVE_PERCENT: u64 = 15;

#[derive(Clone, Copy)]
struct LimitCandidate {
    source: &'static str,
    ceiling_bytes: u64,
    current_bytes: Option<u64>,
}

struct CgroupLimit {
    path: PathBuf,
    source: &'static str,
    ceiling_bytes: u64,
}

pub(crate) struct ResourceBudget {
    slurm_limit: Option<LimitCandidate>,
    cgroup_limits: Vec<CgroupLimit>,
    cgroup_paths: Vec<PathBuf>,
}

pub(crate) struct ResourceSnapshot {
    #[cfg(any(feature = "bam", test))]
    pub(crate) source: &'static str,
    #[cfg(any(feature = "bam", test))]
    pub(crate) allocation_ceiling_bytes: u64,
    #[cfg(feature = "bam")]
    pub(crate) reserve_bytes: u64,
    #[cfg(feature = "bam")]
    pub(crate) phase_baseline_rss_bytes: u64,
    #[cfg(any(feature = "bam", test))]
    pub(crate) current_usage_bytes: u64,
    pub(crate) safe_batch_capacity_bytes: u64,
}

impl ResourceBudget {
    pub(crate) fn discover() -> Self {
        let per_node = std::env::var("SLURM_MEM_PER_NODE").ok();
        let per_cpu = std::env::var("SLURM_MEM_PER_CPU").ok();
        let cpus_per_task = std::env::var("SLURM_CPUS_PER_TASK").ok();
        let cpus_on_node = std::env::var("SLURM_CPUS_ON_NODE").ok();
        let slurm_limit = slurm_limit_candidate(
            per_node.as_deref(),
            per_cpu.as_deref(),
            cpus_per_task.as_deref(),
            cpus_on_node.as_deref(),
        );
        let cgroup_paths = fs::read_to_string("/proc/self/cgroup")
            .map(|groups| cgroup_v2_ancestors(&groups, Path::new("/sys/fs/cgroup")))
            .unwrap_or_default();
        let cgroup_limits = cgroup_paths
            .iter()
            .filter_map(|path| {
                let max = fs::read_to_string(path.join("memory.max")).ok();
                let high = fs::read_to_string(path.join("memory.high")).ok();
                let ceiling_bytes = cgroup_limit_bytes(max.as_deref(), high.as_deref())?;
                Some(CgroupLimit {
                    path: path.clone(),
                    source: cgroup_limit_source(max.as_deref(), high.as_deref()),
                    ceiling_bytes,
                })
            })
            .collect();

        Self {
            slurm_limit,
            cgroup_limits,
            cgroup_paths,
        }
    }

    pub(crate) fn snapshot(&self, phase_baseline_rss_bytes: u64) -> ResourceSnapshot {
        let current_by_path: HashMap<PathBuf, u64> = self
            .cgroup_paths
            .iter()
            .filter_map(|path| cgroup_usage_bytes(path).map(|bytes| (path.clone(), bytes)))
            .collect();
        let cgroup_current = self
            .cgroup_paths
            .iter()
            .find_map(|path| current_by_path.get(path).copied());

        let mut candidates: Vec<_> = self
            .cgroup_limits
            .iter()
            .map(|limit| LimitCandidate {
                source: limit.source,
                ceiling_bytes: limit.ceiling_bytes,
                current_bytes: current_by_path.get(&limit.path).copied(),
            })
            .collect();
        if let Some(mut slurm) = self.slurm_limit {
            slurm.current_bytes = cgroup_current;
            candidates.push(slurm);
        }

        let host_available = if candidates.is_empty() {
            read_mem_available_bytes()
        } else {
            None
        };
        select_snapshot(&candidates, host_available, phase_baseline_rss_bytes)
    }

    #[cfg(feature = "bam")]
    pub(crate) fn sort_limit_mb(&self, requested_mb: usize) -> usize {
        let baseline = crate::telemetry::process_memory_kib()
            .0
            .unwrap_or_default()
            .saturating_mul(1024);
        self.snapshot(baseline).limit_mb(requested_mb)
    }

    pub(crate) fn current_safe_capacity_bytes(&self) -> usize {
        let baseline = crate::telemetry::process_memory_kib()
            .0
            .unwrap_or_default()
            .saturating_mul(1024);
        usize::try_from(self.snapshot(baseline).safe_batch_capacity_bytes).unwrap_or(usize::MAX)
    }
}

impl ResourceSnapshot {
    #[cfg(feature = "bam")]
    pub(crate) fn limit_mb(&self, requested_mb: usize) -> usize {
        capped_memory_mb(requested_mb, self.safe_batch_capacity_bytes)
    }
}

fn slurm_limit_candidate(
    per_node_mb: Option<&str>,
    per_cpu_mb: Option<&str>,
    cpus_per_task: Option<&str>,
    cpus_on_node: Option<&str>,
) -> Option<LimitCandidate> {
    if let Some(mb) = per_node_mb.and_then(parse_u64) {
        if mb == 0 {
            return None;
        }
        if let Some(bytes) = mb.checked_mul(MIB) {
            return Some(LimitCandidate {
                source: "slurm_mem_per_node",
                ceiling_bytes: bytes,
                current_bytes: None,
            });
        }
    }

    let per_cpu = per_cpu_mb.and_then(parse_u64).filter(|mb| *mb > 0)?;
    let cpus = cpus_per_task
        .and_then(parse_u64)
        .or_else(|| cpus_on_node.and_then(parse_u64))?;
    Some(LimitCandidate {
        source: "slurm_mem_per_cpu",
        ceiling_bytes: per_cpu.checked_mul(cpus)?.checked_mul(MIB)?,
        current_bytes: None,
    })
}

#[cfg(test)]
fn slurm_limit_bytes(
    per_node_mb: Option<&str>,
    per_cpu_mb: Option<&str>,
    cpus_per_task: Option<&str>,
    cpus_on_node: Option<&str>,
) -> Option<u64> {
    slurm_limit_candidate(per_node_mb, per_cpu_mb, cpus_per_task, cpus_on_node)
        .map(|candidate| candidate.ceiling_bytes)
}

/// Memory charged to a cgroup, less the inactive file cache the kernel reclaims
/// under pressure; large BAM reads and writes would otherwise fill the limit.
fn cgroup_usage_bytes(path: &Path) -> Option<u64> {
    let current = parse_u64(&fs::read_to_string(path.join("memory.current")).ok()?)?;
    let inactive_file = fs::read_to_string(path.join("memory.stat"))
        .ok()
        .and_then(|stat| {
            stat.lines()
                .find_map(|line| line.strip_prefix("inactive_file "))
                .and_then(parse_u64)
        });
    Some(current.saturating_sub(inactive_file.unwrap_or(0)))
}

fn cgroup_limit_bytes(max: Option<&str>, high: Option<&str>) -> Option<u64> {
    match (max.and_then(parse_u64), high.and_then(parse_u64)) {
        (Some(max), Some(high)) => Some(max.min(high)),
        (Some(max), None) => Some(max),
        (None, Some(high)) => Some(high),
        (None, None) => None,
    }
}

fn cgroup_limit_source(max: Option<&str>, high: Option<&str>) -> &'static str {
    match (max.and_then(parse_u64), high.and_then(parse_u64)) {
        (Some(max), Some(high)) if high < max => "cgroup_v2_memory_high",
        (None, Some(_)) => "cgroup_v2_memory_high",
        _ => "cgroup_v2_memory_max",
    }
}

fn cgroup_v2_ancestors(contents: &str, mount: &Path) -> Vec<PathBuf> {
    let Some(relative) = contents.lines().find_map(|line| line.strip_prefix("0::")) else {
        return Vec::new();
    };
    let mut path = mount.to_path_buf();
    for component in Path::new(relative).components() {
        match component {
            Component::RootDir | Component::CurDir => {}
            Component::Normal(part) => path.push(part),
            Component::ParentDir | Component::Prefix(_) => return Vec::new(),
        }
    }

    let mut ancestors = Vec::new();
    loop {
        if !path.starts_with(mount) {
            return Vec::new();
        }
        ancestors.push(path.clone());
        if path == mount || !path.pop() {
            break;
        }
    }
    ancestors
}

fn select_snapshot(
    candidates: &[LimitCandidate],
    host_available_bytes: Option<u64>,
    phase_baseline_rss_bytes: u64,
) -> ResourceSnapshot {
    if let Some(snapshot) = candidates
        .iter()
        .map(|candidate| {
            let current_usage_bytes = candidate
                .current_bytes
                .unwrap_or(phase_baseline_rss_bytes)
                .max(phase_baseline_rss_bytes);
            snapshot_for(
                candidate.source,
                candidate.ceiling_bytes,
                current_usage_bytes,
                phase_baseline_rss_bytes,
            )
        })
        .min_by_key(|snapshot| snapshot.safe_batch_capacity_bytes)
    {
        return snapshot;
    }

    if let Some(available) = host_available_bytes {
        return snapshot_for("host_mem_available", available, 0, phase_baseline_rss_bytes);
    }

    snapshot_for(
        "fallback_512_mib",
        FALLBACK_BYTES,
        phase_baseline_rss_bytes,
        phase_baseline_rss_bytes,
    )
}

fn snapshot_for(
    source: &'static str,
    allocation_ceiling_bytes: u64,
    current_usage_bytes: u64,
    phase_baseline_rss_bytes: u64,
) -> ResourceSnapshot {
    let reserve_bytes = reserve_bytes(allocation_ceiling_bytes);
    ResourceSnapshot {
        #[cfg(any(feature = "bam", test))]
        source,
        #[cfg(any(feature = "bam", test))]
        allocation_ceiling_bytes,
        #[cfg(feature = "bam")]
        reserve_bytes,
        #[cfg(feature = "bam")]
        phase_baseline_rss_bytes,
        #[cfg(any(feature = "bam", test))]
        current_usage_bytes,
        safe_batch_capacity_bytes: safe_capacity_bytes(
            allocation_ceiling_bytes,
            current_usage_bytes,
        ),
    }
}

fn reserve_bytes(allocation_ceiling_bytes: u64) -> u64 {
    (u128::from(allocation_ceiling_bytes) * u128::from(RESERVE_PERCENT))
        .div_ceil(100)
        .min(u128::from(u64::MAX)) as u64
}

fn safe_capacity_bytes(allocation_ceiling_bytes: u64, current_usage_bytes: u64) -> u64 {
    allocation_ceiling_bytes
        .saturating_sub(current_usage_bytes)
        .saturating_sub(reserve_bytes(allocation_ceiling_bytes))
}

#[cfg(any(feature = "bam", test))]
fn capped_memory_mb(requested_mb: usize, safe_capacity_bytes: u64) -> usize {
    requested_mb.min(usize::try_from(safe_capacity_bytes / MIB).unwrap_or(usize::MAX))
}

fn parse_u64(value: &str) -> Option<u64> {
    value.trim().parse().ok()
}

fn read_mem_available_bytes() -> Option<u64> {
    let meminfo = fs::read_to_string("/proc/meminfo").ok()?;
    let kib = meminfo
        .lines()
        .find_map(|line| line.strip_prefix("MemAvailable:"))?
        .split_whitespace()
        .next()?
        .parse::<u64>()
        .ok()?;
    kib.checked_mul(1024)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reclaimable_file_cache_is_not_counted_as_used_memory() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("memory.current"), "1000\n").unwrap();
        assert_eq!(cgroup_usage_bytes(dir.path()), Some(1000));
        std::fs::write(
            dir.path().join("memory.stat"),
            "anon 100\nactive_file 50\ninactive_file 850\n",
        )
        .unwrap();
        assert_eq!(cgroup_usage_bytes(dir.path()), Some(150));
    }

    #[test]
    fn slurm_per_node_memory_takes_precedence() {
        assert_eq!(
            slurm_limit_bytes(Some("4096"), Some("64"), Some("8"), Some("16")),
            Some(4096 * MIB)
        );
        assert_eq!(
            slurm_limit_candidate(Some("4096"), Some("64"), Some("8"), Some("16"))
                .unwrap()
                .source,
            "slurm_mem_per_node"
        );
    }

    #[test]
    fn slurm_per_cpu_memory_uses_checked_cpu_conversion() {
        assert_eq!(
            slurm_limit_bytes(None, Some("64"), Some("4"), Some("8")),
            Some(256 * MIB)
        );
        assert_eq!(slurm_limit_bytes(None, Some("64"), None, None), None);
        assert_eq!(
            slurm_limit_bytes(None, Some("64"), Some("2"), None),
            Some(128 * MIB)
        );
    }

    #[test]
    fn zero_slurm_memory_means_no_finite_limit_candidate() {
        assert_eq!(slurm_limit_bytes(Some("0"), None, None, None), None);
        assert_eq!(slurm_limit_bytes(None, Some("0"), Some("8"), None), None);
    }

    #[test]
    fn selects_the_cgroup_ancestor_with_the_lowest_remaining_capacity() {
        let snapshot = select_snapshot(
            &[
                LimitCandidate {
                    source: "parent",
                    ceiling_bytes: 16 * MIB,
                    current_bytes: Some(4 * MIB),
                },
                LimitCandidate {
                    source: "child",
                    ceiling_bytes: 8 * MIB,
                    current_bytes: Some(MIB),
                },
            ],
            None,
            0,
        );
        assert_eq!(snapshot.source, "child");
    }

    #[test]
    fn cgroup_path_walks_from_the_process_group_to_its_ancestors() {
        let paths = cgroup_v2_ancestors("0::/job/step/task\n", Path::new("/sys/fs/cgroup"));
        assert_eq!(
            paths,
            [
                "/sys/fs/cgroup/job/step/task",
                "/sys/fs/cgroup/job/step",
                "/sys/fs/cgroup/job",
                "/sys/fs/cgroup",
            ]
            .map(PathBuf::from)
        );
        assert!(cgroup_v2_ancestors("0::/../../host\n", Path::new("/sys/fs/cgroup")).is_empty());
    }

    #[test]
    fn cgroup_memory_high_is_used_when_lower_than_memory_max() {
        assert_eq!(cgroup_limit_bytes(Some("800"), Some("500")), Some(500));
        assert_eq!(cgroup_limit_bytes(Some("800"), Some("max")), Some(800));
    }

    #[test]
    fn reserve_is_fifteen_percent_and_reduces_safe_capacity() {
        assert_eq!(reserve_bytes(1000), 150);
        assert_eq!(safe_capacity_bytes(1000, 200), 650);
    }

    #[test]
    fn higher_cgroup_usage_reduces_the_next_snapshot() {
        let candidate = |current_bytes| LimitCandidate {
            source: "cgroup",
            ceiling_bytes: 1000,
            current_bytes: Some(current_bytes),
        };
        let earlier = select_snapshot(&[candidate(300)], None, 100);
        let later = select_snapshot(&[candidate(600)], None, 100);
        assert!(later.safe_batch_capacity_bytes < earlier.safe_batch_capacity_bytes);
    }

    #[test]
    fn malformed_or_overflowing_memory_values_are_not_unlimited() {
        assert_eq!(
            slurm_limit_bytes(Some("bad"), Some("18446744073709551615"), Some("2"), None),
            None
        );
        assert_eq!(
            cgroup_limit_bytes(Some("18446744073709551616"), Some("max")),
            None
        );
        let snapshot = select_snapshot(
            &[LimitCandidate {
                source: "cgroup",
                ceiling_bytes: 1000,
                current_bytes: None,
            }],
            None,
            400,
        );
        assert_eq!(snapshot.current_usage_bytes, 400);
    }

    #[test]
    fn no_usable_source_uses_a_conservative_512_mib_ceiling() {
        let snapshot = select_snapshot(&[], None, 0);
        assert_eq!(snapshot.source, "fallback_512_mib");
        assert_eq!(snapshot.allocation_ceiling_bytes, 512 * MIB);
        assert_eq!(
            snapshot.safe_batch_capacity_bytes,
            (512 * MIB) - reserve_bytes(512 * MIB)
        );
    }

    #[test]
    fn sort_memory_is_capped_by_shared_safe_capacity() {
        assert_eq!(capped_memory_mb(1024, 512 * MIB), 512);
        assert_eq!(capped_memory_mb(256, 512 * MIB), 256);
    }
}
