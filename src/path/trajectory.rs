// This file is part of ssw_rs_simactuators.
//
// Developed for the Vera C. Rubin Observatory Telescope and Site Systems.
// This product includes software developed by the LSST Project
// (https://www.lsst.org).
// See the COPYRIGHT file at the top-level directory of this distribution
// for details of code ownership.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program. If not, see <https://www.gnu.org/licenses/>.

use serde::{Deserialize, Serialize};

use super::path_segment::PathSegment;

/// What the axis is doing.
#[derive(Serialize, Deserialize, Default, Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    #[default]
    Stopped,
    /// Moving to catch up with a target.
    Slewing,
    /// Following a target (constant velocity, possibly zero).
    Tracking,
    /// Decelerating to a stop (commanded, or before a position limit).
    Stopping,
}

/// A trajectory made of consecutive constant-jerk segments.
///
/// Segment `i` is valid from `segments[i].tai` to `segments[i + 1].tai` and
/// describes motion of kind `kinds[i]`; the last segment extends forever.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct Path {
    segments: Vec<PathSegment>,
    kinds: Vec<Kind>,
}

impl Path {
    /// An empty path; [`Path::push`] at least one segment before using it.
    pub(crate) fn empty() -> Self {
        Self {
            segments: Vec::with_capacity(10),
            kinds: Vec::with_capacity(10),
        }
    }

    /// Build a path from segments and their kinds.
    ///
    /// # Panics
    /// If the vectors are empty or of different lengths.
    pub fn new(segments: Vec<PathSegment>, kinds: Vec<Kind>) -> Self {
        assert!(!segments.is_empty(), "a path needs at least one segment");
        assert_eq!(segments.len(), kinds.len(), "one kind per segment");
        Self { segments, kinds }
    }

    /// A path at rest at `position`.
    pub fn stopped(tai: f64, position: f64) -> Self {
        Self::new(
            vec![PathSegment::stopped(tai, position)],
            vec![Kind::Stopped],
        )
    }

    pub(crate) fn push(&mut self, segment: PathSegment, kind: Kind) {
        self.segments.push(segment);
        self.kinds.push(kind);
    }

    pub fn segments(&self) -> &[PathSegment] {
        &self.segments
    }

    pub fn kinds(&self) -> &[Kind] {
        &self.kinds
    }

    /// The final segment, which extends forever.
    pub fn last(&self) -> &PathSegment {
        self.segments
            .last()
            .expect("a path has at least one segment")
    }

    /// Time at which the slew (or stop) is done: the start of the first
    /// `Tracking` or `Stopped` segment.
    ///
    /// A tracking path may still have a stop at a position limit planned
    /// after this time; see [`Path::last`] for where it finally ends.
    pub fn end_tai(&self) -> f64 {
        self.kinds
            .iter()
            .position(|k| matches!(k, Kind::Tracking | Kind::Stopped))
            .map_or(self.last().tai, |i| self.segments[i].tai)
    }

    fn index_at(&self, tai: f64) -> usize {
        // Index of the last segment starting at or before tai.
        self.segments
            .partition_point(|s| s.tai <= tai)
            .saturating_sub(1)
    }

    /// State of the axis at `tai`. Times before the first segment are
    /// extrapolated from it.
    pub fn at(&self, tai: f64) -> PathSegment {
        self.segments[self.index_at(tai)].at(tai)
    }

    /// What the axis is doing at `tai`.
    pub fn kind_at(&self, tai: f64) -> Kind {
        self.kinds[self.index_at(tai)]
    }

    /// Minimum and maximum position reached from the start of the path on.
    ///
    /// Infinite if the last segment is still moving.
    pub fn position_extremes(&self) -> (f64, f64) {
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        for pair in self.segments.windows(2) {
            let (lo, hi) = pair[0].position_extremes(pair[1].tai - pair[0].tai);
            min = min.min(lo);
            max = max.max(hi);
        }
        let last = self.last();
        min = min.min(last.position);
        max = max.max(last.position);
        if last.velocity != 0.0 || last.acceleration != 0.0 || last.jerk != 0.0 {
            // Moves forever: the direction it ends up going is unbounded.
            let far = last.at(last.tai + 1e9).position;
            if far > last.position {
                max = f64::INFINITY;
            } else if far < last.position {
                min = f64::NEG_INFINITY;
            }
        }
        (min, max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn at_picks_the_right_segment() {
        let path = Path::new(
            vec![
                PathSegment::new(0.0, 0.0, 0.0, 0.0, 1.0),
                PathSegment::new(1.0, 1.0 / 6.0, 0.5, 1.0, -1.0),
                PathSegment::new(2.0, 1.0, 1.0, 0.0, 0.0),
            ],
            vec![Kind::Slewing, Kind::Slewing, Kind::Tracking],
        );
        assert_eq!(path.at(0.5).jerk, 1.0);
        assert_eq!(path.at(1.0).jerk, -1.0);
        assert_eq!(path.at(1.5).jerk, -1.0);
        assert_eq!(path.at(5.0).velocity, 1.0);
        assert_eq!(path.at(-1.0).jerk, 1.0);
        assert_eq!(path.kind_at(1.0), Kind::Slewing);
        assert_eq!(path.kind_at(2.0), Kind::Tracking);
        assert_eq!(path.end_tai(), 2.0);
    }

    #[test]
    fn position_extremes() {
        // Up and back down: v = 1 - t, peaks at t = 1 with p = 0.5.
        let path = Path::new(
            vec![
                PathSegment::new(0.0, 0.0, 1.0, -1.0, 0.0),
                PathSegment::new(3.0, -1.5, 0.0, 0.0, 0.0),
            ],
            vec![Kind::Slewing, Kind::Stopped],
        );
        let (min, max) = path.position_extremes();
        assert!((max - 0.5).abs() < 1e-12);
        assert_eq!(min, -1.5);

        let tracking = Path::new(
            vec![PathSegment::new(0.0, 1.0, 0.1, 0.0, 0.0)],
            vec![Kind::Tracking],
        );
        assert_eq!(tracking.position_extremes(), (1.0, f64::INFINITY));
    }
}
