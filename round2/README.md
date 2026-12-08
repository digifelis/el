# Second revision of Electronics 4683892

This directory supplies the revised equation (12), the effective-cap conversion used in the comparison, and numerical checks. The previous release (commit 4f7e289) remains the reference for numerical comparison.

## Python reproduction

Extract reviewer_reproducibility_v03.zip into a fresh working folder and copy the repository's revision_supplement directory into it. Verify the original manifest before applying changes. Then overlay this directory's yeni_calisma and revision_supplement directories onto the corresponding directories of that working copy. The v03 manifest describes the original files; the replacement files are versioned here.

With the original package dependencies installed, run:

    python check_round2.py PATH_TO_WORKING_COPY PATH_TO_WORKING_COPY/revision_supplement

The test regenerates the 17-scenario coarse grid, compares six output metrics to the archived CSV, evaluates the 1,080 saved optimiser solutions, and exercises the zero-current boundary. The winning-vector checks evaluate fixed solutions and do not repeat stochastic optimisation.

## MATLAB reproduction

Use the licensed project configuration and the disposable-model workflow described in the original package. Use the updated soh_limit_law.m from this overlay in the copied powertrain script directory. Set EVBMS_PT_MODEL_ROOT to the disposable vehicle project root, add the copied powertrain directory and the directory containing pt_round2.m to the MATLAB path, then run pt_round2. This repeats the cold US06 aware_S and aware_RS conditions, writing closed_loop_round2.csv next to the driver. Compare the physical columns with the same keys in revision_supplement/closed_loop_revision.csv. Wall-clock time depends on the machine.
