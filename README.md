# Structural Variant Hotspot Analysis

Research scripts for structural variant (SV) merging, hotspot detection, recurrent SV analysis, and annotation.

## Repository layout

- `SV_merge/`: callset merging, filtering, benchmarking, and hotspot analysis.
- `recurrentSV/`: recurrent SV and population-level analysis.
- `SV_annotation/`: repeat and functional annotation workflows.

## Configuration

Set input and output locations in the configuration section of each script before running. Paths should be supplied through environment variables or command-line arguments; `${DATA_DIR}` marks data locations that must be configured locally. Reference genomes and input datasets are not included.

Scripts are provided for research reproducibility and may require workflow-specific dependencies such as Python packages, R packages, and command-line bioinformatics tools.
