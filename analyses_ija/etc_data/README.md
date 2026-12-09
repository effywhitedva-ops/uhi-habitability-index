# Pandeia / Synphot reference data (not shipped)

The pre-registered PandExo comparison needs the official 2026.7 JWST reference data, the 2026.7 JWST PSF library, and a Synphot atlas layout. Together these are several gigabytes, so they are not included in this deposit. The numerical products of the run (`../tablas/`, `../runs/etc_summary.json`, `../runs/etc_native/`) are included and are enough to read the published comparison without rerunning PandExo.

Install the data **outside this Git tree or under this folder**, then point the environment variables at them. `../scripts/etc_env.sh` looks, by default, for the layout below this directory.

## Official sources (version 2026.7)

Follow the STScI Pandeia Engine installation guide and the PandExo 2026.7 installation page, which list the current archive links:

- Pandeia Engine installation: https://outerspace.stsci.edu/spaces/PEN/pages/77530136/Pandeia+Engine+Installation
- PandExo 2026.7 pre-installation data: https://natashabatalha.github.io/PandExo/installation.html

As of those pages, the 2026.7 JWST archives are:

- Instrument data (~20 MiB): https://stsci.box.com/v/pandeia-data-v2026p7-jwst
- PSFs (~4 GiB): https://stsci.box.com/v/pandeia-psfs-v2026p7-jwst

After unpacking:

- `pandeia_refdata` must be the directory that contains `VERSION_DATA` (typically `pandeia_data-2026.7-jwst`).
- `PSF_DIR` must be the directory that contains `VERSION_PSF`. The official 2026.7 PSF tarball may unpack into a directory still named `pandeia_psfs-2026.7rc1-jwst`; `VERSION_PSF` should read 2026.7. That is the layout used for the shipped comparison.

Synphot (`PYSYN_CDBS`) should point at the `trds` directory of a merged layout: the Synphot “everything” v16 atlas, the Phoenix v3 stellar atlas, and the Vega CALSPEC file `alpha_lyr_stis_011.fits`. The Pandeia guide points to the HLSP reference atlases, including

https://archive.stsci.edu/hlsps/reference-atlases/hlsp_reference-atlases_hst_multi_everything_multi_v16_sed.tar

The Phoenix atlas and the Vega file are listed on the PandExo installation page. Unpacking the “everything” archive produces `grp/redcat/trds`; `PYSYN_CDBS` must name that `trds` directory.

## Check

```bash
python -c "import pandeia.engine; pandeia.engine.pandeia_version()"
```

A successful 2026.7 setup reports Pandeia Engine 2026.7, RefData 2026.7 and PSFs 2026.7, plus the Synphot path.
