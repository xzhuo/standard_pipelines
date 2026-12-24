# SQuIRE Count on Linux x86-64

Use this environment for the Count step in [squire_1.sh](../../squire_1.sh) when you already have alignments and matching reference inputs. The wrapper checks the tools and tests paired-read matching before starting Count.

## Install and verify

Start in the repository root with Conda available in Bash. Use a new environment name if `squire-count` already exists. The host needs `/bin/sh`, GNU coreutils (including `join` and `sort`) and `awk`. The installation requires network access to conda-forge, bioconda, the Python package file host and GitHub, including redirects.

```bash
cd env/squire-count
CONDA_CHANNEL_PRIORITY=flexible PIP_NO_INDEX=1 PIP_NO_DEPS=1 \
  conda env create --solver libmamba --no-default-packages \
  -n squire-count -f squire.yml
conda activate squire-count
python -EsB -m pip check
python -EsB run_squire_count.py --check
python -EsB run_squire_count.py --help
```

The recipe pins 20 Conda versions and excludes the default channels with `nodefaults`. Conda resolves the remaining dependencies. The two pip entries use direct URLs and SHA256 hashes for [SQuIRE 0.9.9.92](https://github.com/wyang17/SQuIRE/tree/885bf4d39cdb98c13036a9019bad12c52f4fd790) and `urllib3-secure-extra` 0.1.0. The inline pip settings limit pip to these two sources for this command.

The check verifies Python dependencies, tool versions, the installed `Count.py` checksum and pairing of two synthetic records. It needs no BAM or reference genome. A successful check prints a line beginning with `PASS: tool versions`.

## Run Count

Replace `--help` in the last command with the arguments that follow `squire Count`. Omit the word `Count`. Prepare the map directory, matching alignment log, and compatible Fetch and Clean inputs first. Use trusted inputs and absolute paths without spaces or shell metacharacters because the upstream code constructs shell commands.

If the check prints `join adapter: True`, the wrapper detected that the host shell passes a literal delimiter to GNU `join`. It corrects the delimiter for the affected paired-read command in its child processes. Set `TMPDIR` to a writable directory that permits script execution if needed. Use the wrapper for each Count invocation. Running the check once leaves direct calls to `squire Count` and the original pipeline unchanged.

## Validation and limits

An online installation on one Linux x86-64 host used Conda 26.1.1, libmamba, a fresh prefix and empty package caches. All 37 installed Conda packages matched the preview by version, build and channel. The environment passed `pip check`, Python imports, tool and source checks, synthetic paired-read matching with the adapter enabled, and Count help output.

The tested versions include Python 2.7.15, SAMtools 1.1, BEDTools 2.25.0 and StringTie 1.3.3. Python 2.7 has reached end of life. Keep this legacy environment isolated. The test covered installation and the checks above. A full biological dataset was not processed in this new environment. Package availability and solver results may change across systems or over time.

Provision trimming, QC, STAR mapping and downstream R analysis separately.
