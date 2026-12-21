# F30a raw tapes (frozen 5f667cec) for the blind check

**Temporary, data-only branch.** It shares no history with `main` and holds no engine code. It will be deleted once the blind checker confirms the download. **No score rows** are included: the score file stays sealed and unrevealed until the blind check locks its results.

- Frozen runner PINS `5f667cec1d046ec92572726ba383bb989e1914bf4bd6010611b706fc3455f5ee`, ZIP `d61a66d97027ce35aa82fffcc36f09bf0550a1ea71ad04fe1ca346f3f09f9885`
- Score commitment (SHA-256 of the sealed, unrevealed score file): `9d43f028807bd3534c1afa950a74d139fc953ea7461c509a130fc764fd1c800a`
- 42 arms (7 grids × active/b0 × dt 2^-9, 2^-10, 2^-11), all terminal with no refusals.

## Get and rejoin

```bash
git clone --single-branch --branch f30a-raw-tapes-5f667cec --depth 1 https://github.com/miahpenn/0-Cosmos-engine f30a-tapes
cd f30a-tapes
sha256sum -c SHA256SUMS-parts.txt     # every part
bash rejoin.sh                        # cat parts -> zips, then checks SHA256SUMS-zips.txt
```

Each zip is split into 45 MB parts (`*.zip.partNN`, joined in numeric order). The seven zips and their hashes are listed in `SHA256SUMS-zips.txt`; they are the same files and hashes posted in the Slack thread "F30a blind check and reveal".
