# Morel fungal community shifts

This candidate accompanies the frozen v5.3 manuscript. Local archive PRJNA1521592 includes 48 indexed SRA runs from 24 soil samples. Anonymous byte-range checks are archived in Anonymous_SRA_Download_Check.csv.

## Run the processed-data workflows

Extract the ZIP into a fresh directory and work inside reproducibility/v5.3. Verify RELEASE_SHA256SUMS.txt before executing scripts. Use Python and the pinned packages in requirements.txt. Work in a scratch copy because workflows regenerate named output files.

    python -m pip install -r requirements.txt
    python empirical.py
    python portable/closure_null.py
    python portable/phase4b_null.py
    python portable/phase4b_public_summary.py
    python portable/phase5a_tan.py
    python figures_v52.py

The first command after installation regenerates the 56 empirical summaries and 1,488 sample distances. The next four regenerate local Fungi-only, local all-ITS, covering-soil and Tan results. The Tan script processes both markers in one invocation, preserving the original random-number stream. Covering-soil counts and UNITE taxonomy are read from Analysis_Inputs/cover. The final script renders the five frozen main figures from Source_Data.

## Archived upstream workflows

The R file documents upstream DADA2 processing and requires the original reads, reference databases and primer processing. The BLAST directory archives the SCNet recovery script, reference metadata, results and accounting. Replaying BLAST requires the original first-pass intermediates and reference databases. The downstream commands above run on packaged inputs. See LICENSE-MIT.txt and DATA_LICENSE.md for the license scope.
