# RNA-seq Workflow Notes

This file supplements the upstream `README.md` with project-specific context for this repository.

## What is preserved here

- Original Snakemake entrypoint: `snakefile`
- Original shell wrappers: `00.jsub.sh`, `01.command.sh`, `01.jsub.sh`
- Original reference-path config template: `config.yaml`
- Original workflow diagram: `workflow.drawio.pdf`

## What still needs adaptation

- `config.yaml` still points to non-existent IAS paths from the source environment.
- `snakefile` expects `salmonrpidx`, but the archived config does not define it.
- Full execution likely needs additional sample metadata beyond a one-column sample list for all downstream outputs to be interpretable.

## Recommended repository policy

- Keep this directory close to the imported source unless there is a clear reason to fork it.
- Put IAS-specific configuration, manifests, and execution notes outside this archive-faithful directory.
