# Placeholders in `code/`

The scripts take their working directory from the environment variable `R`, with a placeholder default. Set `R` to a directory you control before running them.

| file | variable | placeholder | replace with |
|---|---|---|---|
| `code/convert_to_bids.py` | `R` (default) | `<PATH_TO_WORK>` | your working directory |
| `code/bids_common_figshare.py` | `R` (default) | `<PATH_TO_WORK>` | your working directory |
| `code/bids_common.py` | `R` (default) | `<PATH_TO_WORK>` | your working directory |
| `code/convert_to_bids.py` | `X`, `W` | `$R/work/src_extract`, `$R/work/figshare_28319411` | input extraction and output directories under `R` |
