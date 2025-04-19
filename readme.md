# This is the analysis for ENCODE 2025 paper

## Setting up the Environment

To create the Conda environment, run the following command:

```bash
conda env create -f env.yaml
conda activate my_metadensity2
```

## Setting up pre-commit for auto-linting
```
pre-commit install
```
Pre-commit is a framework for managing and maintaining Git pre-commit hooks. It automatically runs checks (like code formatting, linting, or other validations) on your code before you commit it to the repository. This ensures code quality and consistency across the project. 

## Large files are tracked with git-lfs
- [follow this instruction to install git-lfs](https://gist.github.com/pourmand1376/bc48a407f781d6decae316a5cfa7d8ab).
- and [configure](https://docs.github.com/en/repositories/working-with-files/managing-large-files/configuring-git-large-file-storage)