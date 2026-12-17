# Gene Dock 3.7.1

**Do rare gene changes improve how well a model ranks a recorded outcome?** Gene Dock compares simple baselines with models that also use gene identities, pathways or networks. It shows how many people contributed, why others were excluded, how the results differed across collection sites and when the evidence was too limited to choose a model.

Research use only. The published comparisons show **no consistent advantage** for network methods. Independent prostate validation is pending. There is no established diagnostic or treatment use.

## Try it in five minutes

Download the source ZIP, extract it and open **[DEMO.html](DEMO.html)** in a browser. No installation, network connection or study files are needed. In this fictional example, one approach finishes a single point behind the other. Try leaving out site 6 and see what happens.

| Next step | Where to go |
| --- | --- |
| Explore the evidence | [Ovarian record audit and eight evaluations](audit/results/index.html) · [Breast benchmark](docs/BREAST.md) |
| Prepare commands for your own machine | [Offline guide](START.html) · [33 project templates](studies/README.md) |
| Reproduce an analysis | [Record audit](docs/AUDIT.md) · [Reference graph](docs/GRAPH.md) · [Methods](docs/METHODS.md) |
| Help improve Gene Dock | [Starter tasks and research priorities](ROADMAP.md) · [Contributing](CONTRIBUTING.md) |

Open HTML files from the extracted folder. The project codes share one fictional example per workflow. A template does not establish performance for that cancer.

## How it works

![A local run holds out each site for scoring. Saved totals can also rebuild the ovarian report without fitting.](docs/architecture.svg)

[Read the workflow and find the code](docs/ARCHITECTURE.md). The four fixed models remain the default. The walkthrough explores optional model selection.

## Install dependencies and run tests

Use CPython 3.12 in the project root. Check an unmodified release with just the standard library.

```sh
python -B -m genedock verify --strict
```

Strict verification rejects extra files, including hidden folder settings and Python caches. If it fails, run `python -B -m genedock verify` to check the listed files, then retry strict verification on a clean copy.

For numerical work, create an environment outside the project. Installation needs package access.

```sh
python -m venv ../study-env
. ../study-env/bin/activate
python -m pip install -r requirements.txt
python -B -m unittest discover -s tests
```

In Windows PowerShell, replace the activation line with `..\study-env\Scripts\Activate.ps1`. The [automated checks](docs/CI.md) use synthetic examples. One optional test needs the external graph. Some link checks require filesystem support.

### Reproduce the walkthrough

With the environment active, choose an unused output directory outside the project.

```sh
python -B -m genedock.shift demo OV ../demo-OV-shift
python -B -m genedock verify-run ../demo-OV-shift
```

Open `../demo-OV-shift/index.html`. Expect 160 fictional profiles, eight sites and 766 pairs. The [site guide](docs/SHIFT.md) explains the scores.

## Data and release scope

Real [local studies](docs/STUDIES.md) need separate inputs and a verified graph. Keep study files, local reports and [receipts](docs/RECEIPTS.md) private. Use fictional examples in issues.

V3.7.1 retains the V3.7 scientific code, protocols, receipts and earlier study outputs. See the [changelog](CHANGELOG.md) and [independent validation plan](docs/VALIDATION.md).

[MIT licence](LICENSE) for the original software and documentation · [Data credits and separate terms](NOTICE.md)
