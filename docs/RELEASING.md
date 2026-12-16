# Releasing hxex to PyPI

Releases are published by `.github/workflows/publish.yml` when a GitHub release is published.
It uses PyPI "trusted publishing", so no token is stored in the repository.

## One-time setup (reserving the name `hxex`)

A PyPI name is only held once a first release has been uploaded. A "pending publisher" lets
the first publish from GitHub create the project.

1. Create an account on https://pypi.org and enable two-factor authentication.
2. On PyPI, open **Account settings, Publishing** and add a **pending publisher** with:
   - PyPI project name: `hxex`
   - Owner: `tuttlelm`
   - Repository name: `hxex`
   - Workflow name: `publish.yml`
   - Environment name: `pypi`
3. On GitHub, open the repository's **Settings, Environments** and create an environment
   named `pypi`. Optionally require your own approval before it can run.

## Making a release

1. Set `version` in `pyproject.toml` and commit it to `main`.
2. On GitHub, **Releases, Draft a new release**: create a tag `v<version>` (for example
   `v0.0.1.dev1`) targeting `main`, then publish the release.
3. The workflow checks that the tag matches the version, builds the sdist and wheel, runs
   `twine check`, and publishes. The first successful publish creates the PyPI project and
   claims the name.

## Notes

- A version such as `0.0.1.dev1` is a pre-release. While *hxex* has no regular release,
  `pip install hxex` (and uv) install the newest pre-release anyway: both fall back to a
  pre-release when no regular version matches (checked 2026-12-16: pip and uv both pick
  `0.0.1.dev1`). Only once a regular release exists does a later pre-release need
  `pip install --pre hxex` (uv: `--prerelease allow`). So a placeholder release is what anyone
  installing *hxex* from PyPI gets until the first regular release.
- Build and check locally before releasing: `uv build` (or `python -m build`), then
  `twine check dist/*`.
- Before a release, search everything in the built packages (both the sdist and the wheel)
  for private names. The sdist holds the repository's tracked files, except the development
  records (`docs/HISTORY.md`, `docs/AUDIT_*.md`), which `pyproject.toml` leaves out.
- PyPI releases cannot be replaced: a version number can be used only once, and deleting a
  release does not free it.

## The tutorial data

The tutorial (`docs/guide/tutorial.md`, part 2 in `tutorial-fits.md`) downloads `hxex_b5_tutorial.zip` from a GitHub release
of its own, tagged `tutorial-data-N`. Such a release carries only that file: `publish.yml`
publishes to PyPI only for tags starting with `v`.

1. Build the zip and check it end to end, both notebooks in turn (about an hour and a half on
   a CPU, about half an hour with a GPU; needs the `notebook` extra): `python docs/tutorial/make_tutorial.py SPECEXPORT_DIR OUT_DIR --run`, where
   `SPECEXPORT_DIR` holds the published B5 SpecExport data. This also redraws the pages'
   figures in `docs/images/tutorial_*.png`; commit them if they changed.
2. Until the tutorial is announced (or cited), replace the zip on the current release: on
   GitHub, **Releases**, edit `tutorial-data-N`, delete its `hxex_b5_tutorial.zip`, attach
   the new `OUT_DIR/hxex_b5_tutorial.zip` under the same name, and save. The tag and the
   page's link stay as they are.
3. Once it has been announced, never change what a published link downloads: **Releases,
   Draft a new release**, create the tag `tutorial-data-N` (the next number) on `main`,
   attach the zip, mark it as a pre-release so it is not shown as the latest *hxex* release,
   publish, and update the download link in `docs/guide/tutorial.md`.
4. If the zip's size changed noticeably, update the size the page gives (`39 MB`).

A new zip is needed only when the notebooks, their helpers, the README, or the licence change:
the data do not.
Status: `tutorial-data-1`, not yet announced (owner, 2026-10-21).
