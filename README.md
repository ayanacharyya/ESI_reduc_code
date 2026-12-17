# ESI_reduc_code

**Author:** Ayan Acharyya (with the ESI wavelength coefficients taken from Jane Rigby's `esi_wavesol.py`)

Utility scripts for checking and post-processing **Keck/ESI echelle spectra** that have been reduced with IRAF.
The scripts help to
- check whether the IRAF aperture **trace** and **dispersion solution** are good enough,
- clean ESI 2D images (mask bad rows/columns and pixels above/below thresholds), and
- **combine the individual echelle orders** of flux-calibrated, dispersion-corrected 1D spectra into one spectrum, treating the overlapping regions between orders properly and cleaning spurious spikes.

They were written for the 2016–2017 ESI observing runs of lensed galaxies (e.g. S1723 at z ≈ 1.33, S2340 at z ≈ 1.42, J1050 at z ≈ 3.625, J1458 at z ≈ 3.487).

> **Note:** the code is written in **Python 2** (e.g. `print 'text'` statements), and input/output paths, file names and redshifts are hard-coded near the top of each script. Edit those variables to match your own data before running.

## Requirements

- Python 2.7
- `numpy`, `scipy`, `matplotlib`, `pandas`
- `astropy` (FITS I/O, convolution)
- `PyAstronomy` (`pyasl`, used for air ↔ vacuum wavelength conversion)
- IRAF-reduced ESI data products (aperture database files, `*_dispcor_fluxcal.fits` spectra, etc.)

## Repository structure

| File / folder | Description |
|---------------|-------------|
| `check_dispsol.py` | Checks whether the dispersion (wavelength) solution obtained with IRAF for ESI is good enough, by comparing it with the approximate ESI dispersion solution from the Keck ESI website and with the expected positions of known emission lines (CIII], [OII], [NeIII], H) at the target redshift. |
| `check_trace.py` | Checks whether the aperture trace obtained with IRAF (read from an IRAF `database/ap*` file) is good enough, by overplotting the Legendre-polynomial trace of each order on the 2D image. |
| `imutils.py` | Utility routines used for cleaning and processing ESI 2D images: masking columns/rows (optionally replacing them by the median of neighbouring pixels) and masking pixels above/below given thresholds. |
| `spec_combine.py` | Main script: combines and cleans flux-calibrated, dispersion-corrected echelle spectra of several orders by appropriately treating the overlapping regions; optionally plots each order, the dispersion solution and the full combined spectrum, and writes the result to an ASCII file. |
| `spec_utils.py` | Library of utility routines used by `spec_combine.py` (and the other scripts) — see below. |
| `database/` | Example IRAF aperture database file (`aplast`). |

### Functions in `spec_utils.py`

| Function | Purpose |
|----------|---------|
| `get_fitsspec(filename)` | Read data and header from the last HDU of a FITS file. |
| `write_fits(filename, data, head)` | Save an array (with header) as a FITS file. |
| `mask_img(filename, hi_thresh, lo_thresh)` | Zero out pixels above/below thresholds in a FITS image. |
| `get_txtspec(filename, wrmin, wrmax, ...)` | Read an ASCII spectrum into a `pandas` DataFrame, optionally clean and plot it. |
| `plot_spec(spec, fout, ...)` | Plot a spectrum. |
| `domask(spec, jj, ...)`, `cleanspec_old(...)` | Mask suspicious pixels in a spectrum. |
| `wt_mean(data, error, sky)` | Combine overlapping pixels by an inverse-variance weighted mean (`get_least_error` is an older, unused alternative). |
| `wc(...)`, `get_dispsol(wc_file, ap_max, ...)` | Evaluate the IRAF 2D (`ecidentify`-style) dispersion solution from a database file. |
| `writespec_txt(spec, fout, z, filename)` | Write a combined spectrum to an ASCII file with a header. |

## Usage

All scripts are run directly with Python; behaviour is controlled by flags (`0`/`1`) and paths set near the top of each script, plus at most one optional positional argument.

```bash
# Check the IRAF trace (optional argument: input image name, default 'std1_cos_clean')
python check_trace.py std1_cos_clean

# Clean / mask an ESI 2D image (argument: FITS file name, default 'std1_cos.fits')
python imutils.py std1_cos.fits

# Check the IRAF dispersion solution against the ESI reference solution and known lines
python check_dispsol.py

# Combine echelle orders into one spectrum (optional argument: order to display, default 2)
python spec_combine.py 2
```

Useful switches in `spec_combine.py` (edit in the script):

| Variable | Default | Meaning |
|----------|---------|---------|
| `show_disp_sol` | 0 | Plot the dispersion solution |
| `show_ord`, `show_ord_all` | 0 | Plot one order (`order_to_show`) / all orders individually |
| `show_full`, `show_full_all` | 0, 1 | Plot the full combined spectrum for one / all objects |
| `clean` | 0 | Clean spurious spikes from the spectrum |
| `mask_bad_col` | 1 | Mask user-specified bad observed-wavelength ranges (`mask_lim_arr`) for each object |
| `write` | 0 | Write the combined spectrum to an ASCII file in `outpath` |
| `check`, `inspect`, `pause` | 0, 0, 1e-5 | Debugging: print/visualise the cleaning step pixel by pixel |
| `is_wave_air` | 1 | Whether the wavelength solution is in air (converted to vacuum) |
| `ap_max` | 10 | Number of echelle orders (apertures) |
| `sig_thresh`, `thresh`, `npix` | 5, 7, 2 | Thresholds for flagging/cleaning bad pixels |
| `path`, `fn`, `z_arr`, `outpath` | – | Input directories, file names, redshifts and output directory for each object |
