# Installation

SignalVelocity needs Python 3.9 or newer, numpy, matplotlib and pyBigWig. It runs on Linux and macOS.

## With conda

```bash
git clone -b dev/v0.3-easy-cli https://github.com/forrest1988/signalvelocity.git
cd signalvelocity
conda env create -f environment_minimal.yaml
conda activate signalvelocity
pip install -e .
```

This environment also contains pyGenomeTracks (for figures with genes) and deepTools (only for the old v0.2.0 workflow).

## With pip

```bash
pip install "git+https://github.com/forrest1988/signalvelocity.git@dev/v0.3-easy-cli"
```

For the [pyGenomeTracks track](pygenometracks.md), also install pyGenomeTracks in the same environment:

```bash
conda install -c conda-forge -c bioconda pygenometracks
```

## Check the installation

```bash
signalvelocity --version
```

In a clone of the repository, `pytest tests` runs the tests. The viewer tests need Node.js and are partly skipped
without it.
