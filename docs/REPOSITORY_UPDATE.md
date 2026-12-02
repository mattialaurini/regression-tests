# Updating the GitHub working tree to version 1.2.0

This package contains the complete 100/1000/3600-second NIST protocol and its
reference observations, alongside the unchanged PK/PD code and references.
It is ready to copy into the existing repository after reviewing the diff.
The existing archived release is not overwritten, and no new DOI is guessed.

1. Open the existing repository folder in GitHub Desktop / Finder.
2. Copy the package files into that folder, preserving the `.git` directory
   and local experiment outputs. Do not initialize a new Git repository.
3. Remove these obsolete tracked files if they remain after copying:
   * `nist/nist_diagonal_grid_v250/nist_diagonal_reuse.m`
   * `nist/nist_diagonal_grid_v250/nist_diagonal_reuse_eligible.m`
   * `nist/nist_diagonal_grid_v250/reference/removal_changes.json`
   * `nist/nist_diagonal_grid_v250/planned_candidates.csv`
   Also remove the temporary repository-root helpers, if present:
   * `run_nist_1000s_tests.m`
   * `run_nist_ablation_keep_1000s.m`
   * `retain_existing_nist_1000s.m`
4. Review the source/data/documentation changes in GitHub Desktop. Keep the
   existing PolyForm license and seven-author citation metadata.
5. Run the Python checks below; then commit and push the reviewed changes.
6. Publish a new versioned release `v1.2.0`. After the linked archive produces
   the new release DOI, insert that actual DOI into the manuscript's code
   availability statement and the citation metadata. Do not label the earlier
   release DOI as the DOI for this new version.

```bash
python3 scripts/verify_distribution.py
python3 nist/scripts/verify_package.py
python3 -m unittest discover -s nist/tests -v
python3 -m unittest discover -s tests -v
```

All NIST entry points now use the common budget schedule directly. The
separate temporary `run_nist_1000s_tests.m` helper and its companion files
are unnecessary in this release; do not add them to the clean repository.
