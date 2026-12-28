# Large Choptuik Verification Archive (Release Asset / Zenodo)

To keep the Git repository lightweight and fast to clone (~23 MB), the single large (>50 MB) Choptuik verification supplement is distributed as a **GitHub Release asset** (on tag `v1.0.0`) and in the linked **Zenodo** deposit rather than committed directly to Git history:

- `Choptuik-All-Ell-Mode-Stability-code.zip` (~80 MB) — full 170-file verification supplement for `preprints/critical-collapse-and-censorship/Choptuik-All-Ell-Mode-Stability.pdf`.

### Checksum Verification

After downloading the archive from the [`v1.0.0` GitHub Release](https://github.com/jannikls/general-relativity/releases) or Zenodo, verify its SHA-256 digest against [`../../SHA256SUMS.release-assets`](../../SHA256SUMS.release-assets):

```sh
shasum -a 256 -c SHA256SUMS.release-assets
```
