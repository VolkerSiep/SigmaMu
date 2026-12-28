# Releasing a new version

## Checklist 
1. Create a feature branch `prepare_release`:
   ```bash
   git switch devel
   git pull
   git switch -c prepare_release
   ```

2. Bump version (if not done):
   1. Bump version in [pyproject.toml](../../pyproject.toml).
   2. Complete section on new version in [release_notes.rst](../source/release_notes.rst). 

3. Validate and establish functionality:
   1. Assure via `pytest` that the test suite runs without failures. Run in IDE or in project directory:
       ```bash
       pytest
       ```
       
   2. Run all examples and validate expected outcome.
   3. Assure that documentation is generated without errors. Run consecutively:
      ```bash
      cd doc  # if not already in doc directory
      make clean
      make html
      ```
      Generic class parameters and some `numpy` and `scipy` symbols are excluded in
      [conf.py](../source/conf.py). Sphinx might treat those correctly in the future. 
      Try to remove those and see if the warnings of unresolved references still appear.

4. Prepare for `readthedocs`:
   1. Logon to [readthedocs.org](https://app.readthedocs.org/accounts/login/) using `GitHub App` and visit the `SigmaMu` project.
   2. Assure that all required data files are included in [MANIFEST.in](../../MANIFEST.in)
   3. Review [.readthedocs.yaml](../../.readthedocs.yaml) and align with latest guideline.
      Update if adequate, and align required version numbers (python, Ubuntu).
   4. Enter the project settings and change the default branch to `dev`, also enable `Build pull requests for this project`. Save settings.
   5. Create PR from `prepare_release` to `dev`. A preview version of the documentation is generated and linked to in the PR on `GitHub`.
   6. Fix occurring issues. Each `push` to `GitHub` will trigger the doc preview to rebuild for assessment.
   7. Enter project settings and change default branch back to `main`, disable `Build pull requests for this project`.

5. Complete release on `GitHub`:
   1. Complete PR of `prepare_release` to `dev`.
   2. Define and execute PR of `dev` to `main`. 
   3. The previous step will also trigger the documentation to be built and published on `readthedocs.org`. Validate the published documentation.
   4. Create a release on `GitHub` in the `Releases` section, `Draft a new release`.
      Give the version number (consistent) as a tag, and provide a brief title.
      Select the appropriate `Release label` and publish release.

6. Publishing the package on [pypi.org](https://pypi.org/).
   1. Figure out how to do this (currently I lost my 2FA access and wait for support.) 
    
