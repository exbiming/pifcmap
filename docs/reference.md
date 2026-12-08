# Plant17 reference

The Plant17 reference contains the fixed grammar profiles and functional annotations used by pIFCmap. The software and reference are versioned separately. The default preset for pIFCmap v1.2.2 is `plant17_v2026.04.23`.

## Download and verify

The default is downloaded from the [reference-assets release](https://github.com/exbiming/pifcmap/releases/tag/reference-assets) on first use. To install it explicitly:

```bash
pifcmap ref install plant17_v2026.04.23
```

pIFCmap downloads the compressed bundle and its SHA-256 file, verifies the checksum, and checks the extracted reference before registering it. A successful installation prints `ok` and reports the numbers of reference entries and calibration files. A failed reinstall leaves the existing reference in place.

The default registry is `~/.pifcmap/references`. Set `PIFCMAP_REFERENCE_ROOT` before installation and prediction if you prefer a different registry. Set `PIFCMAP_REFERENCE_DOWNLOAD_BASE_URL` if you use a mirror that serves both the archive and its checksum at their original filenames.

```bash
pifcmap ref list
pifcmap ref check plant17_v2026.04.23
```

## Use a reference offline

Download `pifcmap-reference-plant17-v2026.04.23.tar.gz` and its `.sha256` file from the [reference-assets release](https://github.com/exbiming/pifcmap/releases/tag/reference-assets) and transfer both files to the target machine. Verify the checksum before extracting:

```bash
sha256sum -c pifcmap-reference-plant17-v2026.04.23.tar.gz.sha256
tar -xzf pifcmap-reference-plant17-v2026.04.23.tar.gz
pifcmap ref register plant17_v2026.04.23 ./pifcmap-reference-plant17-v2026.04.23
pifcmap ref check plant17_v2026.04.23
```

For a single run, you can skip registration and use `-r` with the extracted directory. A compatible custom reference can be supplied in the same way.

```bash
pifcmap -i idrs.fa -m idr -o results -r ./pifcmap-reference-plant17-v2026.04.23
```
