#!/usr/bin/env python
"""Print Makefile variable assignments from pipeline config.

This script extracts variables from pipeline.yaml and prints them in a format
that can be included directly in the Makefile. Usage:

    python scripts/print_make_vars.py --config config/pipeline.yaml > .makevars.config

Output format:
    CELLTYPE := all_cells
    PROJECT := my_project
    H5AD_PATH := data/my_project/input.h5ad
    ...
"""

import argparse
import sys
from pathlib import Path


def get_cell_type(config: dict) -> str:
    """Extract and normalize cell_type from pipeline config.

    Returns 'all_cells' if not specified or null.
    """
    cell_type = config.get('analysis', {}).get('cell_type', 'all_cells')
    return cell_type if cell_type else 'all_cells'


def main():
    parser = argparse.ArgumentParser(description='Print Makefile vars from pipeline config')
    parser.add_argument('--config', required=True, help='Path to pipeline.yaml config file')
    args = parser.parse_args()

    config_path = Path(args.config)

    if not config_path.exists():
        print(f"Error: Config file not found: {config_path}", file=sys.stderr)
        sys.exit(1)

    try:
        import yaml
    except ImportError:
        print("Error: PyYAML not installed. Run: uv pip install pyyaml", file=sys.stderr)
        sys.exit(1)

    with open(config_path) as f:
        config = yaml.safe_load(f)

    if config is None:
        print("Error: Config file is empty or invalid", file=sys.stderr)
        sys.exit(1)

    # Extract required variables
    project = config.get('project_name', '')
    celltype = get_cell_type(config)

    # Extract input paths
    h5ad_path = config.get('input', {}).get('h5ad_path', '')
    metadata_path = config.get('input', {}).get('metadata_path', '')

    # Extract preprocessing paths
    preprocess = config.get('preprocess', {})
    raw_h5ad = preprocess.get('raw_h5ad_path', '')

    # Derive preprocessed path from raw path
    if raw_h5ad:
        preproc_h5ad = str(Path(raw_h5ad).with_suffix('')) + '_preprocessed.h5ad'
    else:
        preproc_h5ad = ''

    # Check if covariate adjustment is enabled
    has_covariate = 'covariate_adjustment' in config

    # Print Makefile variable assignments
    print(f"CELLTYPE := {celltype}")
    print(f"PROJECT := {project}")
    print(f"H5AD_PATH := {h5ad_path}")
    print(f"METADATA_PATH := {metadata_path}")
    print(f"RAW_H5AD := {raw_h5ad}")
    print(f"PREPROC_H5AD := {preproc_h5ad}")
    print(f"HAS_COVARIATE := {'True' if has_covariate else 'False'}")


if __name__ == '__main__':
    main()
