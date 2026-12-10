===============
Version History
===============

.. towncrier release notes start

v0.1.0 (2026-12-09)
===================

New Features
------------

- Added ``SimError`` and the initial module structure in ``lib.rs``.
- Added the new ``SimError::PathOutOfRange`` error.
- Added ``Limit``, ``AxisLimits::limit_at`` and ``SimActuator::at_limit``.
- Added the ``AxisLimits`` module and initial ``lib.rs`` exports.
- Added ``Path`` and ``Kind``, a sequence of ``PathSegment``.
- Added the ``path`` sub-module with ``PathSegment``.
- Added ``SimActuator``, which tracks PVT demands, and stops.
- Added ``PathSegment::position_extremes``.
- Added ``PathError`` with errors returned by the ``Path`` module.
- Added a jerk-limited slew and stop planner (``Pvt``, ``compute_slew``, ``compute_stop``).
- Updated ``compute_slew`` so that it reports the state as ``Stopping`` when braking due to approaching a limit.
- Added handling of position limits: ``Path`` now stores a ``Kind`` per segment and reports its position extremes; ``compute_slew`` brakes to stop exactly at a limit when tracking a target moving towards it, parks at the limit when the target leaves the range before it can be reached, and rejects paths that would cross a limit (``SimError::PathOutOfRange``).


Documentation
-------------

- Added the ``track`` example.
- Improved the ``track`` example so that users can pass parameters using the command line.


Other Changes and Additions
---------------------------

- Added the license to ``Cargo.toml``.
- Added the version history file and news fragments directory.
- Added GitHub workflows to check CI, dependencies, formatting and news fragment creation.
- Added cargo-deny rules: licenses must be GPL-3.0-compatible, crates must come from crates.io only, ``version = "*"`` dependencies are not allowed, and duplicate crate versions only produce warnings.
- Added license headers to source files.
- Added license and copyright files.
- Added ts-pre-commit-config configuration files.
- Added serde and serde_json dependencies.
