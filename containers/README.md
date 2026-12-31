SeqNado builds the images its Snakemake rules run in. This page is for maintainers.

## Images

| Folder | Image | VERSION |
|---|---|---|
| `containers/core/` | `ghcr.io/milne-group/seqnado-core` | `X.Y.Z` |
| `containers/r/` | `ghcr.io/milne-group/seqnado-r` | `X.Y.Z` |
| `containers/tools/<tool>/` | `ghcr.io/milne-group/seqnado-<tool>` | `<tool version>-<build>` |

`seqnado-<name>` is an image SeqNado builds for its rules. `seqnado` alone is the
image people run. No prefix means the tool's own project publishes it.

Each folder has `pixi.toml`, `pixi.lock` (linux-64 and linux-aarch64),
`VERSION` and `smoke.sh`. Tool images share `containers/tools/Dockerfile`.

## Updating dependencies

You need [pixi](https://pixi.sh).

| To update | Do this |
|---|---|
| One tool image | `python containers/update.py macs3 3.1.1` |
| One tool in core | `python containers/update.py core samtools=1.25` |
| Everything in core | `python containers/update.py core --all` |
| An R package | `python containers/update.py r bioconductor-deseq2=1.50.2` |
| BamNado, MCCNado, PlotNado, QuantNado, mcc-peaks | Release it in its own repo, then change its pin in `seqnado/containers.py` |
| A Python package shared with SeqNado | Edit `pyproject.toml`, run `.github/scripts/generate_environments.py`, then `python containers/update.py core` |

The helper edits `pixi.toml`, re-locks both architectures, bumps `VERSION` if the
image's inputs changed, and prints the diff.

* Tool images: a new tool version starts at build `0`; any other change
  increments the build.
* core and r: a changed direct dependency bumps the minor version; anything else
  (re-lock, Dockerfile, copied files) bumps the patch version.
* `--all` leaves alone Python, the block synced from `pyproject.toml` and lines
  ending in `# hold`. Check the diff for major upgrades.
* If the change is already committed (a Dockerfile edit, a Dependabot PR), add
  `--base main`. A change to the tools Dockerfile needs this for every tool image.

A monthly workflow keeps one issue listing newer releases, with the command for
each. It changes nothing else.

## Releasing an image: two PRs

Images are not built on pushes or pull requests. A release builds any image whose
version is not published yet. To publish one earlier, run the *Build containers*
workflow by hand.

1. **Image PR.** Commit the files the helper changed. To test the image first, run
   *Build containers* on the branch: it builds and smoke-tests the changed images
   on amd64 and arm64 without publishing. After merging, run it on `main` to
   publish. Nothing uses the image yet.
2. **Pin PR.** Copy the digest from the publish job's summary into
   `seqnado/containers.py`, with the version beside it. Merging puts the image
   into use from the next SeqNado release.

## When images are rebuilt

Only when their own inputs change: the Dockerfile and the files in the image's
folder. SeqNado releases and changes to workflow, CLI or docs code rebuild
nothing.

CI hashes each image's inputs (everything except `VERSION` and `smoke.sh`) and
compares the hash with the label on the published image:

| Under the `VERSION` tag | Result |
|---|---|
| Both platforms, same hash | skip |
| Nothing | build, test, publish |
| Different hash, or a platform missing | fail: raise `VERSION` |

A pull request fails if an image's inputs changed without a new `VERSION`.
Running the workflow on a branch that only changes `smoke.sh` runs the new test.

To see the plan locally: `python containers/images.py plan --base main`.

## First publication of an image

* CI publishes with the built-in `GITHUB_TOKEN`; no secrets are needed. The
  Milne-Group organisation must allow public packages.
* GHCR says "denied" both for a missing package and for a private one. CI only
  reads that as "not published" for names in `containers/unpublished.txt`. Add a
  new image there.
* New packages are private. Make the package public, then remove its line.
* If publishing failed partway, run the *Build containers* workflow on `main`
  again.

## Image size

CI reports the compressed size of each image and architecture. If
`containers/size_baseline.json` has an entry, more than 10% growth fails. Record
the first released sizes there, in bytes, and update them when growth is
intended:

```json
{"seqnado-macs3": {"amd64": 123456789, "arm64": 120000000}}
```
