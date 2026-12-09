# Plant17 reference

Plant17 contains the reference groups, their functional annotations and the models that pIFCmap uses to assign IDR classes. pIFCmap 1.2.2 downloads `plant17_v2026.04.23` on first use and verifies it before mapping your sequences.

## Install or check Plant17

To download the reference before your first prediction, or check an existing installation:

```bash
pifcmap ref install plant17_v2026.04.23
pifcmap ref check plant17_v2026.04.23
```

Both commands report `ok` on success. To see the names and locations of installed references, run `pifcmap ref list`.

## Use Plant17 offline

On a machine with internet access, open the [Plant17 download page](https://github.com/exbiming/pifcmap/releases/tag/reference-assets). Under **Assets**, download **both** `pifcmap-reference-plant17-v2026.04.23.tar.gz` and the accompanying `.tar.gz.sha256` file. Transfer them to the offline machine, where pIFCmap should already be installed. From the directory containing both files, run:

```bash
sha256sum -c pifcmap-reference-plant17-v2026.04.23.tar.gz.sha256
```

After the checksum reports `OK`, extract the archive and register the reference:

```bash
tar -xzf pifcmap-reference-plant17-v2026.04.23.tar.gz
pifcmap ref register plant17_v2026.04.23 ./pifcmap-reference-plant17-v2026.04.23
pifcmap ref check plant17_v2026.04.23
```

Registration links to the extracted directory, so keep it in place. For a single run, you can skip registration and give pIFCmap the directory directly:

```bash
pifcmap -i idrs.fa -m idr -o results -r ./pifcmap-reference-plant17-v2026.04.23
```

## Change the storage or download location

The default reference directory is `~/.pifcmap/references`. To use another location, set `PIFCMAP_REFERENCE_ROOT` before installation and use the same setting when running predictions. To download from a mirror, set `PIFCMAP_REFERENCE_DOWNLOAD_BASE_URL` to the directory URL that serves the archive and checksum under their original filenames.
