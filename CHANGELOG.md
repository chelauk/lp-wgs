# lp-wgs: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0 - 2026-11-30

Initial release of lp-wgs, created with the [nf-core](https://nf-co.re/) template.

### Added

- Run shallow whole-genome sequencing analysis from paired-end FASTQs or indexed BAMs, with alignment QC and MultiQC reporting.
- Call copy-number changes with ACE, ichorCNA, ASCATlp, BayesCNA, or AneuFinder. Optionally use MEDICC2 to infer phylogenies from ACE or ichorCNA segments.
- Support patient-matched normal WIG generation for ichorCNA.
- Run AneuFinder 1.34.0 from the versioned Quay BioContainers image and publish per-sample copy-number models, BED files, and PDF plots.
- Add paired-end and stub tests for AneuFinder and a synthetic chr21 workflow test covering mapping, QC, ACE, ichorCNA, and AneuFinder.
- Add RO-Crate metadata for the workflow.

### Fixed

- Align the manifest, parameter schema, and project links with `chelauk/lp-wgs`.
- Use a tab-delimited chr21 BED fixture for regional coverage in the full workflow test.
