[![Logo](https://img.shields.io/badge/OSMF-OpenFreeEnergy-%23002f4a)](https://openfree.energy/)
[![build](https://github.com/OpenFreeEnergy/gufe/actions/workflows/ci.yaml/badge.svg)](https://github.com/OpenFreeEnergy/gufe/actions/workflows/ci.yaml)
[![coverage](https://codecov.io/gh/OpenFreeEnergy/gufe/branch/main/graph/badge.svg)](https://codecov.io/gh/OpenFreeEnergy/gufe)
[![Documentation Status](https://readthedocs.org/projects/gufe/badge/?version=latest)](https://gufe.readthedocs.io/en/latest/?badge=latest)
[![pre-commit.ci status](https://results.pre-commit.ci/badge/github/OpenFreeEnergy/gufe/main.svg)](https://results.pre-commit.ci/latest/github/OpenFreeEnergy/gufe/main)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.8296913.svg)](https://doi.org/10.5281/zenodo.8296913)

# gufe

gufe is a toolkit for developers of software related to alchemical free energy calculations,
containing data models and abstract base classes.

Looking to run a free energy calculation? You're probably looking for [openfe](https://github.com/OpenFreeEnergy/openfe)

## License

This library is made available under the [MIT](LICENSE) open source license.

## API stability

Our 1.0 releases follow semantic versioning and we will make an effort to keep the 1.0 API stable.

## Installation

To install, run

```conda install -c conda-forge gufe```

OpenFF Toolkit is optional; it is only required when converting SmallMoleculeComponent objects to or from OpenFF molecules.
Install the optional toolkit from conda-forge with:

    conda install -c conda-forge openff-toolkit-base

The separate openff-units dependency remains required.

## Authors

The Open Free Energy development team.

## Acknowledgements

[Open Free Energy](http://openfree.energy) is an [Open Molecular Software Foundation](https://omsf.io/) hosted project.
