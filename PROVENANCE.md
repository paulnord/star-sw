# Summer 2026 EEMC tree recreation codebase

This branch records the working codebase assembled in summer 2026 for
recreating STAR EEMC Run15 trees and supporting Run13 recovery checks.

## Starting point

The STAR base code was taken from:

- https://github.com/star-bnl/star-sw.git
- branch: SL19b

This working area uses a sparse checkout of the STAR packages needed for
the EEMC tree-making workflow.

## Additional inherited pieces

Some required EEMC tree-making and QA/statistics code was not present in the
public SL19b checkout. Those files were copied from existing STAR user areas
and prior production workflows.

Known inherited/local components include:

- EEMC tree-making macros
- EEMC tree containers and tree maker support
- Run13/Run15 scheduler XML
- Chris/TDSS-derived QA/statistics macros
- local scripts used to generate run lists, check trees, and submit jobs

## Summer 2026 purpose

The main goal was to reconstruct a working environment for recreating Run15
EEMC trees.

During that work, additional checks and utilities were added for Run13 tree
cleanup, HPSS backup, catalog validation, and recovery.

## Local modifications

Paul Nord, summer 2026:

- Reconstructed the EEMC tree-making workflow from SL19b and inherited code
- Added Run13 and Run15 scheduler support files
- Added scripts for checking tree consistency and run/file coverage
- Added scripts for copying, regenerating, and restoring Part1/Part2/Part3 files
- Added an input-staging sanity check to `makeEEmcTreePart1.C` so failed SUMS/XRootD staging is reported explicitly rather than producing tiny bogus Part1 trees

## Files intentionally not tracked

ROOT files, logs, scheduler output, compiled libraries, MuDst catalog snapshots,
and scratch data products are intentionally not tracked unless explicitly added.
