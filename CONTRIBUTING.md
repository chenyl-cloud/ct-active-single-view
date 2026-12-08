# Contributing

Use a GitHub issue for a bug report or question. Include the release tag or commit, Python and dependency versions, the command you ran, and a short diagnostic. For a numerical discrepancy, include the affected endpoint, condition, and observed and reference values.

Run the [data-free tests](docs/reproduction.md#verify-a-checkout) before submitting a pull request. Changes to selection, matching, calibration, or aggregation should include an appropriate regression check and a description of the affected scientific endpoint. Add new experimental results under a new run identifier with their data version and configuration.

Commit the source, configuration, and compact results needed to explain your change. Keep acquired datasets, per-replay arrays, databases, and traces in local run directories. Regenerate the root checksum list after staging the intended files. [Data attribution](docs/data.md) · [Repository license](LICENSE)

```bash
git ls-files -z | grep -zvxF SHA256SUMS | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS
git add SHA256SUMS
```

## Reproducibility reports

Use the [reproducibility issue form](https://github.com/chenyl-cloud/ct-active-single-view/issues/new?template=reproduction.yml) and identify the version, environment, commands, and first discrepant result. Preserve the inputs and outputs of the published study when proposing a new analysis.
