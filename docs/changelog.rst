Changelog
=========

Unreleased
----------

Fixed

* **Sky no longer attenuated twice.** The SkyCalc radiance is already at the ground, but the sky
  path sent it through ``K_opt``, which carries atmospheric extinction. The 1 nm box-averaged
  SkyCalc transmission is now divided out of the sky path (both the LSF and the boxcar path). The
  sky is 17% brighter at 550 nm and 44% brighter at 412 nm than before; for a 5800 K star on
  ``bench_r1800`` the 1 h, SNR 10 limit at 550 nm moves from V = 19.79 to 19.72 and the SNR of a
  V = 19 star in 900 s from 8.54 to 8.23. Read- and source-limited cases (CSHELL) are unchanged.

Changed (these used to return a number; they now raise)

* ``Telescope``, ``Instrument``, ``Sky`` and ``LFASTETC`` are immutable after construction:
  setting an attribute raises ``AttributeError``. Changing a telescope that an ``LFASTETC`` had
  already been built from used to leave the engine on stale rates (SNR 7.95 against 12.07 for a
  fresh 40-telescope engine). Cached arrays (throughputs, sky rates, wavelength grids) are
  read-only. Use ``Instrument.replace(...)`` or build a new object.
* ``LFASTETC(apply_extinction=True)`` with an LSF (the default) raises ``ValueError``; it was
  silently ignored. It still works with ``lsf=None``.
* ``snr_grid`` rejects negative or non-finite exposure times and non-finite magnitudes;
  ``exptime_vs_mag`` rejects non-finite magnitudes.
* ``Source.flat(kind=...)`` rejects anything but ``"fnu"`` and ``"flam"`` (a typo used to mean
  ``"flam"``); ``Source.from_arrays`` rejects negative or non-finite flux and wavelengths.
* A callable ``qe`` must return finite values in [0, 1]; ``oversample`` must be an integer.
* ``reads_needed`` raises ``ValueError`` when the reads it would return are shorter than
  ``Instrument.min_exptime`` (bare CSHELL, 4800 K star at J = 0, 300 s: 53 reads needed, 37 fit).
* Bench presets stop at 870 nm (combiner dichroic transition; flat placeholder QE beyond).
  ``bench_316_7p0_o1``, ``bench_600_13p9_o1`` and ``bench_740vph_o1`` are clipped there and
  ``bench_860_30p9_o1`` (996-1164 nm) is removed.

Added

* ``LFASTETC.read_plan(source, exptime, margin)``: reads, read time, the most reads that fit above
  the minimum read time, whether the plan is feasible and why not.

Docs

* "Known limitations" rewritten: it no longer says there is no line-spread function or that only
  blackbodies are supported, and it now lists the placeholder inputs (spectrograph efficiency, QE,
  slit loss, Bench sampling) and what the noise model leaves out.

0.1.3 (2026-10-29)
------------------

Changed

* The matplotlib style the notebooks used (``plt.style.use('gks')``, a file only the author had)
  ships in the package as ``data/lfast.mplstyle`` and is applied when ``lfast_etc.plotting`` is
  imported. The notebook preamble no longer sets a style.

0.1.2 (2026-10-29)
------------------

Added

* ``Instrument.setting_window(center_nm)``: the ``(lo, hi)`` range one setting covers, one free
  spectral range for CSHELL and the full range otherwise. The notebooks use it to restrict CSHELL
  grids to one echelle setting.
* ``notebooks`` extra (``pandas``, ``jinja2``) for the result tables in the example notebooks;
  also in ``dev``.

Changed

* Notebooks 01-04, 06 and 07: science and narrative updates (Thomas Wevers): instrument-mode table,
  single-setting CSHELL examples, 10-min per-target overhead and single-input array trade in 03,
  10,000 K SN Ia SED, Argus reference depths, afterglow time-to-redshift and a 60-min array trade in
  04, formatted tables and interpretation in 06 and 07. All ten notebooks rebuilt on the 0.1.1
  library (full extraction aperture, Brown et al. CSHELL detector, LSF) and the quoted numbers
  re-derived from the new outputs.

0.1.1 (2026-10-29)
------------------

Code review, notebooks and documentation pass (see the GitHub issues #2 to #30 for the full list).

Fixed

* ``K_opt`` samples below ``KOPT_EPS = 1e-6`` are telluric cores and count as zero, together
  with the interpolation intervals next to them, so the 687 nm O2 B band on the
  ``bench_316_7p0_o1`` preset is NaN instead of a 5x finite exposure-time spike (#12).
* ``ETCResult.valid`` marks the usable bins. ``exptime()`` no longer broadcasts the requested
  SNR into invalid bins; ``at()`` returns the sample at an exact bin centre (also on a one-bin
  grid) and never interpolates across or into an invalid bin (#37).
* An explicit ``wavelength_min_nm``/``wavelength_max_nm`` is now clipped to the preset bandpass
  as well as to the data range, with a clear error when nothing is left (#2).
* A float ``wavelength`` selector outside the grid raises instead of snapping to the edge bin (#3).
* Web: the zero-throughput fraction follows the solved quantity (#4); summary percentiles are
  ``null`` rather than bare ``NaN`` for all-NaN ranges (#5).
* ``n_telescopes=0`` raises instead of falling back to 20 (#6).
* ``ETCResult.at`` interpolates across NaN bins instead of into them (#7).
* Finite-value checks on magnitudes, exposure times, line parameters, ``reads_needed`` margin;
  efficiencies bounded by 1; clearer web messages for ``inf`` (#8).
* ``Instrument.from_preset(preset, **overrides)`` can override ``name``; ``from_arrays`` with a
  bad band raises ``ValueError`` (#9).
* Science notebooks 06-10 no longer require the gitignored ``memo/figures`` directory (#10).
* ``Telescope`` warns for the 50 um fiber through the combiner (#11).
* The peak-pixel estimate follows the most heavily loaded combiner input (a full 20-group for
  ``N = 21``) instead of averaging over inputs (#36); ``Telescope.telescopes_on_brightest_input``.
* ``reads_needed`` rejects ``margin > 1`` (#39).
* ``Instrument`` accepts the default ``full_well = inf`` (or ``None``) as "unknown";
  ``summary()["saturated_fraction"]`` is then ``None`` (#46).
* Overflowed ``snr``/``exptime`` raise ``ValueError`` instead of returning ``inf``; the web API
  bounds ``snr`` (1e6) and ``exptime`` (1e9 s) and serialises every non-finite value as ``null``
  (#47).
* Notebook 07 integrates the stated 50 A AGN window (507.5 to 512.5 nm) and names the estimator
  (#35); notebook 10 integrates one 40 A CSHELL setting (1550 to 1554 nm) and labels the RV
  number as a photon-only, assumed-Q bound (#34).

Added

* ``.readthedocs.yaml``: the Sphinx site builds on Read the Docs with the ``docs`` and ``web``
  extras and pandoc (#26).
* Plot helpers: ``ETCResult.plot_noise_budget``, ``plot_spectrum`` and ``simulate``,
  ``to_table``; ``LFASTETC.plot_throughput``, ``plot_sky``; ``Source.plot``;
  ``plotting.plot_vs_n_telescopes``, ``equivalent_diameter_axis``, ``sky_surface_brightness_ab``.
* The ten notebooks rewritten as a walkthrough for new users, with checks and exercises.
* This documentation: concepts, instruments (preset table generated from the TOML files),
  telescope, sources, sky, sensitivity, plot gallery, web API, contributing.
* GitHub Actions: tests on Python 3.11-3.13 and a documentation build.

Changed

* Docs: the landing and notebooks pages follow the ``wcc-etc`` layout (inline SOS logo, prose
  overview, visible table of contents) instead of ``sphinx-design`` card grids, which is no longer a
  docs dependency. The logo lives in ``docs/_static/``.
* Line-spread function and detector pixels: ``LFASTETC(lsf="gaussian"|"tophat"|None,
  oversample=8)``. The source, sky and the resolved SkyCalc transmission (``K_opt``'s 1 nm
  atmosphere divided out) are evaluated on a fine working grid, convolved with the LSF (Gaussian
  of FWHM one resel, or the fiber-image top hat with the camera blur) and integrated over each
  detector pixel (``ETCResult.pixel``, a ``PixelResult`` with per-extracted-pixel rates, ``snr``,
  ``exptime``, ``peak_e_per_pixel``, ``simulate()``) and over each resolution element (the
  per-resel API, now the sum of its pixels). ``"gaussian"`` is the default; ``lsf=None`` and a
  ``"uniform"`` grid are the reference boxcar. Smooth-source resel numbers move by ~1e-4 (source)
  and ~1e-3 (sky); narrow lines keep their equivalent width and get the instrument's width.
  ``Sky.transmission_smoothed``; ``LFASTETC.sky_radiance(per="resel"|"pixel")`` and
  ``plotting.sky_surface_brightness_ab(etc, per=...)`` report the sky as the spectrograph sees it.
* ``Telescope.throughput_cascade()`` and ``LFASTETC.throughput_cascade()`` /
  ``plot_throughput_cascade()`` lay the shipped ``K_opt`` out as the Choi et al. (2026) budget:
  the paper's wavelength-independent stages (``CHOI_STAGES``) plus a derived residual for mirror,
  corrector and fiber attenuation, then injection, seeing, spectrograph, slit and QE.
* ``seeing_psf="choi"`` is the new default: the seeing factor comes from a table calibrated to both
  shipped ``eta_fib`` curves with the paper's non-seeing blur, so 1.5 arcsec costs 0.69 at 550 nm
  rather than the bare-Moffat 0.62. ``"moffat"`` and ``"gaussian"`` remain.
* CSHELL detector from Brown et al. (2026, SPIE 14149, Table 1; the IRTF measurements of the
  Hughes 256x256 SBRC InSb): dark current 0.5 e-/s/pix (the IRTF page's 5 e-/s was the K-band
  background through the IRTF), read noise 22 e- at 6 Fowler samples, 55,000 e- 1%-linear well at the
  default bias, QE 0.8. CSHELL faint limits recover about 1 mag relative to the 5 e-/s assumption.
* The extraction aperture is the full fiber image (#13): ``n_pix = pixels_per_resel *
  fiber_image_px``, with a circular image by default and the native 6 px height set explicitly
  for the CSHELL slit modes. Sky, dark and read-noise terms grow accordingly (x2.2 on the Bench);
  ``fiber_image_px=1.0`` restores the reference notebook's dispersion-only count.
* The peak pixel uses a rendered fiber-image profile (#19): ``Instrument.profile`` is
  ``"tophat"`` (default), ``"uniform"`` or ``"gaussian"``; ``peak_fraction``, ``pixel_image()``
  and ``plot_profile()`` expose it. Saturation flags and ``reads_needed`` follow.
* ``Telescope(seeing_arcsec=...)`` scales the point-source throughput with a Moffat (or Gaussian)
  seeing disc integrated over the fiber, relative to a placeholder 1.0 arcsec reference (#14);
  ``fiber_coupling()`` and ``plot_fiber_coupling()`` expose it. The sky path is unchanged.

* Full wells are sourced instead of placeholders: 87,500 e- for every Bench mode (WIYN STA1
  CCD page, 1% linearity to 63,000 e-) and, for CSHELL, 55,000 e- (Brown et al. 2026; superseding the 40,000 e- inferred from the IRTF page). Saturation flags, ``reads_needed`` and the web markers follow.
* The duplicated wavelength-selector and box-band code paths are merged.

0.1.0 (2026-10-21)
------------------

* First release: per-resel ETC reproducing the reference LFAST ETC notebook (2026-10-12) to 1e-6;
  WIYN Bench reference mode plus 14 modes from the WIYN configuration table; three CSHELL modes;
  18 um / 50 um fibers with the combiner model and ``telescopes_per_input``; sensitivity maps,
  limiting magnitudes, exposure versus magnitude, ``reads_needed``; Flask/Bokeh browser ETC with
  a JSON API; notebooks 01-10.
