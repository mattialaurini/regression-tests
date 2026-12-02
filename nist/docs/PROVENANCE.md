# Provenance

This package retains the original NIST box-vertex algorithms from the
regression-tests distribution, together with the validated QP recovery,
node instrumentation and common feasible initial points. It does not contain
the enclosing-simplex variant. The original observation data and finite study
domains are preserved in `data/frozen_inputs.mat` and the model catalog.

Both experiment families use one scheduled budget for each requested
accuracy. Only observations matching this protocol are included as reference
results. `reference/RESULTS_STATUS.json` records the completeness of the observations.
`reference/numerical_source_sha256.json` verifies the distributed sources.

The parameter boxes are study choices rather than NIST-prescribed domains.
NIST supplies the observed data, models and reference estimates. MATLAB,
Gurobi and the SCIP/Python dependencies are external software.
