# Electronics 4683892 revision evidence

Use this supplement with the original versioned reviewer package (reviewer_reproducibility_v03.zip, SHA-256 a9b3a84158913255af13b5e32afb89024e3408fd54daca10a22f5421175ab421). Its README describes the numerical environment, five equation tests, vehicle dependencies and original reference results. The separate CORA raw archive is only needed to repeat the raw-data extraction. The public data identifiers and licensing information are in the original package. No vendor vehicle model or public deposit URL is included here.

## Reproduce the revision

In the v03 Python environment, set EVBMS_PACKAGE to the absolute path of a working copy of the extracted v03 package. Use a fresh extraction of this supplement when generating new CSVs.

* Run python revision_studies.py to compute the current-trace equivalence test, resistance and margin sweep, health-interacting joint aging fit and demand-to-feasible-power transfer test.
* Run python aging_by_health.py for the per-health-state cap fits.
* Run python revision_studies.py --bench for six optimisers, thirty matched seed indices (1000–1029), three weight vectors and two operating points. The original-weight WLTP arm is a repeat. The CSV contains the best objective per seed. The comparative results use within-condition medians.
* Run python run_vehicle_revision.py --package PATH_TO_V03 --model-root PATH_TO_GENERATED_PROJECT with licensed MATLAB R2025b, Simulink and Powertrain Blockset. Add --rc for the four-arm polarization experiment. Both commands copy the model before running and print the new output directory. The upper model directory must contain VirtualVehicle/VirtualVehicle/VirtualVehicle.prj. The original package documents Composer variants and solver configuration.
* The static CSV adds the six missing aware_S runs and repeats the unaware and aware_RS cases. The official BMS values in the manuscript come from the verified v03 reference CSV. The RC CSV includes all four arms. Positive pack current is discharge. Window time integrates intervals with terminal cell voltage outside 3.2–4.15 V. Timing columns are machine-specific.
* The trace MAT files contain timestamped MATLAB result structures for the critical US06 cycle. Run python plot_traces.py with SciPy and Matplotlib to regenerate the paired current and voltage figure.
* File hashes for this supplement are in SHA256SUMS.txt. This supplement contains measured simulation output. The polarization constants and the alternative age-rate coefficient are sensitivity assumptions. None of these experiments measures absolute cold-pack voltage accuracy or physical lifetime.
