# OpenFAST release process

Releases are merged into `main` from a release candidate branch (`rc-X.Y.Z`) or from `dev`.
Patch releases (e.g. 5.0.1) are usually prepared on `rc-X.Y.Z`.

## Prep
### pull request
1. Create the release changelog in `docs/changelogs/vX.Y.Z.md` (see the prior release for the layout)
   * PR header and milestone link, release checklist, `Release Overview`, `Contribution Acknowledgements`, `Statistics`, `Changelog`, `Input file changes`, `Known issues`, `Precompiled Windows Binaries`
   * include all PRs that will be in the release -- check the milestone and `git log --first-parent --merges vPREV..rc-X.Y.Z` so that nothing is missed, and fix the milestone on any PR that is not on it
2. Post the PR into `main` with the contents of the changelog as the PR description
3. Get reviews and address all issues

### Windows build check
Before posting the PR, run the `deploy` workflow with `workflow_dispatch` on the `rc-X.Y.Z` or `dev` branch.
This checks that the Windows executables build, and the `build-windows-executables` job log gives the
Intel Fortran (`ifx`), Visual Studio, and MATLAB versions for the `Precompiled Windows Binaries` section of the changelog.

### PR branch updates
1. Check out the branch to merge in and verify builds on VS if any changes for VS or new files added
2. Update the documentation version in `docs/conf.py` (`release`, and `version` for a minor or major release)
3. Update the versions in `docs/source/user/api_change.rst`
   * add a section for the new version, even if it only says that no input file changes were made
   * MoorDyn is a freeform file: new optional MoorDyn sections or options get a note, not a table entry
   * removed output channels that cause a fatal error when listed in an `OutList` count as input file changes
4. Update `openfast_io/pyproject.toml` (`openfast_io` package, published to PyPI by the `deploy` workflow on release)
5. Update `glue-codes/python/pyproject.toml` (for `pyOpenFAST`)
6. Verify readthedocs builds correctly

****

## Posting the release
### r-test
1. Merge the r-test release branch (e.g. `rc-X.Y.Z`) into r-test `main` with a merge commit and add an annotated tag `vX.Y.Z`
2. Update the r-test pointer on the OpenFAST release branch to the r-test merge commit (not always necessary)

### Main repository
1. Merge PR
2. Create release with new tag
   * Copy everything from `Release Overview` down from the changelog .md file into the release notes
   * check the `Precompiled Windows Binaries` section against the tool versions used by the `deploy` workflow run (see below)
   * check the `create discussion` box
   * Post
3. Check that the `publish-to-pypi` job of the `deploy` workflow published `openfast_io` with the new version
4. Delete `rc-` branch if merging from one

### Windows executables build and upload
Publishing the release starts the `deploy` workflow, which builds the Windows executables in the `build-windows-executables` job (`.github/scripts/build_windows_executables.bat`). It can also be started manually with `workflow_dispatch` on the release tag.

1. Check the job log for the version string of the executables (it comes from `git describe`, so it should be `vX.Y.Z` when built from the tag) and for the Intel Fortran, Visual Studio and MATLAB versions
2. Download the `openfast-binaries` artifact from the workflow run. The artifact is not attached to the release automatically.
3. Attach these files to the release. Do not upload `Registry.exe`, which is also in the artifact.
    - [ ] `AeroDisk_Driver.exe`
    - [ ] `AeroDyn_Driver.exe`
    - [ ] `AeroDyn_Driver_OpenMP.exe`
    - [ ] `AeroDyn_Inflow_C_Binding.dll`
    - [ ] `AeroDyn_Inflow_C_Binding_OpenMP.dll`
    - [ ] `BeamDyn_Driver.exe`
    - [ ] `DISCON.dll`
    - [ ] `DISCON_ITIBarge.dll`
    - [ ] `DISCON_OC3Hywind.dll`
    - [ ] `FAST.Farm.exe`
    - [ ] `FAST.Farm_OpenMP.exe`
    - [ ] `FAST_SFunc.mexw64`
    - [ ] `HydroDyn_C_Binding.dll`
    - [ ] `HydroDyn_Driver.exe`
    - [ ] `IfW_C_Binding.dll`
    - [ ] `InflowWind_Driver.exe`
    - [ ] `InflowWind_Driver_OpenMP.exe`
    - [ ] `MoorDyn_C_Binding.dll`
    - [ ] `MoorDyn_Driver.exe`
    - [ ] `OpenFAST-Simulink.dll`
    - [ ] `OpenFAST.exe`
    - [ ] `OpenFAST_Double_Release.exe`
    - [ ] `OpenFAST_OpenMP.exe`
    - [ ] `OrcaFlex_Driver.exe`
    - [ ] `SED_Driver.exe`
    - [ ] `SeaState_C_Binding.dll`
    - [ ] `SeaState_Driver.exe`
    - [ ] `SoilDyn_Driver.exe`
    - [ ] `SubDyn_Driver.exe`
    - [ ] `TurbSim.exe`
    - [ ] `TurbSim_OpenMP.exe`
    - [ ] `UnsteadyAero_Driver.exe`

#### Manual build (only if the `deploy` workflow does not work)
1. Pull main and tags
   * `git fetch --tags OpenFAST`
   * `git fetch OpenFAST main:main`
   * `git checkout main`
2. Delete `vs-build` and checkout again
   * `rm -rf vs-build`
   * `git checkout vs-build`
3. Set a couple of VS files to not track changes on files that VS wants to update Windows related stuff in
   ```
   git update-index --assume-unchanged vs-build/MAPlib/MAP_dll.vcxproj vs-build/Registry/FAST_Registry.vcxproj
   ```
4. Compile the executables listed above with `vs-build/OpenFAST.sln` (`Release`, `OpenMP_Release`, `Double_Release` for `OpenFAST` only, and `Matlab_Release` for the Simulink library, all `x64`)
   * Run one of the executables and check the version info. Muck about with VS if there is an issue.
   * Also run `dumpbin.exe /dependents <exe>.exe` to check static linking
   * NOTE: build the simulink last -- it messes up some things otherwise
   * `FAST_SFunc.mexw64` is built from MATLAB
   * for `OpenFAST-Simulink.dll`, change `additional dependencies` in the `OpenFAST-Simulink` project in `FAST` to point to correct install of MATLAB
5. Upload all files
6. Unset the no tracking of files
   ```
   git ls-files -v | grep "^[a-z]"
   git update-index --no-assume-unchanged <files-from-cmd-above>
   ```

## Post-release
### Docker Image push to ghcr.io
The `docker-build-and-push` job in the `deploy` workflow is disabled because it runs out of memory on GitHub Actions.
1. Build latest `OpenFAST/main` image locally
2. Push image to ghcr.io/openfast/openfast using tags `latest` and `<version>`

### Clean up
1. Close the release milestone (move anything still open to the next milestone first)
2. Merge `main` into `dev`
