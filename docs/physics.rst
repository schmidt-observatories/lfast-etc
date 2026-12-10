Physics
=======

Results are reported per **resolution element** on a grid with one point per resel,
:math:`\lambda_{j+1} = \lambda_j (1 + 1/R)`, :math:`\delta\lambda_j = \lambda_j / R`, and, since the
line-spread function was added (:ref:`lsf`), per **detector pixel** as well (``result.pixel``).
The per-bin noise logic is that of the reference LFAST ETC notebook (2026-10-12), which the
test-suite reproduces to 1e-6 with ``lsf=None``.

Source
------

A :class:`~lfast_etc.Source` is a relative SED shape :math:`s(\lambda)` and one magnitude. The
band flux of the magnitude in a box band of centre :math:`\lambda_0`, width :math:`\Delta\lambda`
and Vega zero point :math:`f_{\nu,0}` (Bessell et al. 1998) is

.. math:: F_{band} = f_{\nu,0}\,10^{-0.4 m}\,\frac{c\,\Delta\lambda}{\lambda_0^2},

and :math:`F_\lambda(\lambda) = s(\lambda)\,F_{band}/\int_{band} s\,d\lambda` in
W m\ :sup:`-2` nm\ :sup:`-1`. The frequency width :math:`c\Delta\lambda/\lambda_0^2` is the
reference-notebook approximation; the exact :math:`c\Delta\lambda/(\lambda_{lo}\lambda_{hi})`
differs by ~1% (0.01 mag). Lines are multiplicative Gaussians added *after* normalisation, so
``mag`` is the continuum magnitude.

Stellar electron rate
---------------------

With :math:`N` telescopes of area :math:`A` each, point-source telescope throughput
:math:`K_{opt}(\lambda)`, spectrograph efficiency :math:`S_{opt}` (times the slit throughput for
slit modes) and detector QE,

.. math:: N_*(\lambda_j) = N\,A\,K_{opt}\,S_{opt}\,QE\;\frac{F_\lambda\,\delta\lambda_j}{hc/\lambda_j}
   \quad [\mathrm{e^-\,s^{-1}\ per\ resel}].

:math:`N_*` is **not** divided by the number of pixels: the source is one process spread across
:math:`n_{pix}` pixels by the optics.

Throughput conventions
----------------------

The bundled curves follow Choi et al. (2026, SPIE 14147). :math:`K_{opt}` is the end-to-end
*point-source* throughput of the telescope + fiber at the reference airmass; it **already
contains** the fiber injection efficiency :math:`\eta_{fib}` (the 50 um and 18 um
:math:`K_{opt}` curves differ by exactly :math:`\eta_{fib,50}/\eta_{fib,18}`) and the site
extinction. Hence

* star (point source): :math:`K_{opt}`,
* sky (fills the fiber uniformly, no injection loss): :math:`K_{opt}/(\eta_{fib}\,T_{atm})`.

The SkyCalc radiance is the sky as it arrives at the ground, so the atmospheric extinction inside
:math:`K_{opt}` must not be applied to it a second time: the sky path divides :math:`K_{opt}` by
the SkyCalc transmission :math:`T_{atm}` box-averaged over 1 nm (the sampling of :math:`K_{opt}`,
floored at 0.2). Before 0.1.4 the sky went through the atmosphere twice, which made it 17% too
faint at 550 nm (44% at 412 nm) and sky-limited Bench depths about 0.07 mag too deep. The division
uses SkyCalc's atmosphere (PWV 2.5 mm) for the one in :math:`K_{opt}` (LBLRTM, 5 mm), so it is
exact in the continuum and approximate inside water bands.

``apply_extinction`` is ``False`` by default; set it to ``True`` only with a
:math:`K_{opt}` that excludes the atmosphere, and only with ``lsf=None`` (with an LSF the resolved
transmission is always applied once, and asking for it again raises ``ValueError``).

Sky
---

The SkyCalc table (ESO sky model at 2640 m, Paranal-like aerosols since SkyCalc has no Kitt
Peak site; airmass 1.3, PWV 2.5 mm, **moon up** 45 degrees away at 45 degrees altitude, R=20,000
sampling) gives the radiance :math:`B_{sky}` in ph s\ :sup:`-1` m\ :sup:`-2` um\ :sup:`-1`
arcsec\ :sup:`-2`. Every SkyCalc sample inside a resel is averaged (nearest sample if the resel is
narrower than the table sampling). With the fiber solid angle :math:`\Omega`,

.. math:: N_{sky}(\lambda_j) = \frac{N\,A\,\Omega\,K_{opt}/(\eta_{fib}\,T_{atm})\,S_{opt}\,QE\,
   B_{sky}\,\delta\lambda_j}{n_{pix}} \quad [\mathrm{e^-\,s^{-1}\,pixel^{-1}}].

:math:`T_{atm}` takes the atmosphere inside :math:`K_{opt}` back out, because :math:`B_{sky}` is
already the radiance at the ground (see "Throughput conventions").

Pass ``Sky(path, scale)`` to use another SkyCalc file or a crude moon scaling (see :doc:`sky`).

SNR and exposure time
---------------------

For a total exposure :math:`t` split into :math:`n_{exp}` reads (Howell 2006),

.. math:: \mathrm{SNR} = \frac{N_* t}{\sqrt{N_* t + n_{pix}\,(N_{sky} + D)\,t + n_{pix}\,n_{exp}\,RN^2}}.

``exptime`` inverts this quadratic for :math:`t` at a target SNR. Bins where :math:`K_{opt} < 10^{-6}`
(telluric cores, ``lfast_etc.telescope.KOPT_EPS``) are invalid and return NaN. The sky-subtraction noise term :math:`(1 + n_{pix}/n_{sky})` of
Howell is omitted, as in the reference notebook (a sky fiber is assumed well sampled).
:math:`n_{pix}` is Howell's full extraction aperture, ``pixels_per_resel`` (the dispersion width
of one resel: 2.2 pixels on the Bench, 6 / 5 / 2.5 for the CSHELL modes at 2.7 km/s per pixel)
times ``fiber_image_px`` (the spatial height of the fiber image; see :ref:`aperture`). Because :math:`N_* \propto
10^{-0.4 m}` the limiting magnitude at fixed :math:`(t, \mathrm{SNR})` is also a quadratic and is
solved analytically; ``snr_grid`` evaluates the SNR on a (magnitude, exposure) grid the same way.

Telescope combination
---------------------

* ``combine="fiber"`` (18 um fibers through the 20-to-1 combiner): :math:`N_*` and :math:`N_{sky}`
  scale with :math:`N`, dark current and read noise are paid once per combiner input,
  :math:`n_{in} = \lceil N / 20 \rceil` (``telescopes_per_input``). Beyond one array the SNR
  therefore grows as :math:`\sqrt{n_{in}}` on top of the single-array value; set
  ``telescopes_per_input=None`` for an idealised single combiner.
* ``combine="independent"`` (50 um fibers, one spectrum per telescope, co-added afterwards):
  :math:`D \to N D` and :math:`RN^2 \to N\,RN^2`, so :math:`\mathrm{SNR} = \sqrt{N}\,\mathrm{SNR}_1`
  exactly.

.. _aperture:

Extraction aperture and detector profile
----------------------------------------

A fiber-fed spectrograph images the fiber face onto the detector, so one resel is a disc
``pixels_per_resel`` wide along the dispersion direction and ``fiber_image_px`` high across it
(#13). ``fiber_image_px=None`` (the default) assumes a circular image, ``fiber_image_px =
pixels_per_resel``; the CSHELL slit modes set it to the native 6 px fiber image explicitly because
the slit narrows the dispersion direction only. ``fiber_image_px=1.0`` reproduces the reference
notebook, which counted the dispersion direction alone. Howell's :math:`n_{pix}` is the product,
so the sky, dark and read-noise terms all scale with the fiber-image height; for the Bench at
3.7 e- this is the dominant faint-end sensitivity (a factor 2.2 in :math:`n_{pix}`). Replace the
default with the measured 1x1-binned fiber-image height when the LFAST team supplies it.

The *shape* of that disc sets the brightest pixel (#19). ``Instrument.profile`` chooses it:

* ``"tophat"`` (default): an elliptical top hat of those two diameters, the image of a uniformly
  illuminated fiber face, convolved with a 0.35 px Gaussian camera blur;
* ``"uniform"``: the light spread evenly over :math:`n_{pix}` pixels (peak fraction
  :math:`1/n_{pix}`, the pre-#19 convention);
* ``"gaussian"``: a Gaussian with those FWHMs (lower peak than the top hat because of its wings).

The image is rendered on a 20x sub-pixel grid centred on a pixel centre (the worst case) and binned
to pixels; ``Instrument.peak_fraction`` is the largest pixel's share and ``plot_profile()`` draws
it. Seeing does not enter: the fiber scrambles the input, so the detector profile is the same in
any seeing. For the Bench's 2.2 x 2.2 px image the top hat puts 25% of the resel in the peak
pixel, versus 21% uniform and 17% Gaussian.

Saturation
----------

The brightest pixel is :math:`(f\,(N_* + n_{pix} N_{sky})\,p + D)\,t/n_{exp}` with :math:`p` the
``peak_fraction`` above and :math:`f` the fraction of the telescopes on the most heavily loaded
input (a full group of 20 for ``N = 21``, one telescope in independent mode), flagged against
``full_well``; ``reads_needed`` returns the smallest :math:`n_{exp}` that keeps it under a margin of
the well, and raises if that many reads would each be shorter than ``Instrument.min_exptime``
(``read_plan`` returns both limits and the reason). The image is centred on a pixel, the maximum for a single resel; for a continuum
source the neighbouring resels add along the dispersion, which makes the single-resel peak about
5% conservative for the top hat and about 10% optimistic for the Gaussian. An
``Instrument`` without a ``full_well`` (``inf``) is never flagged and reports
``saturated_fraction = None``.

.. _budget:

Throughput budget (Choi et al. 2026)
------------------------------------

The shipped :math:`K_{opt}` and :math:`\eta_{fib}` curves are the end product of the
component-by-component budget of Choi et al. (2026, SPIE 14147, 1414736). Two facts about the
data let the budget be reconstructed without the paper's intermediate curves:

* ``K_opt_50 / K_opt_18`` equals ``eta_fib_50 / eta_fib_18`` at every wavelength to 1e-15, so
  :math:`K_{opt} = H(\lambda)\,\eta_{fib}(\lambda)` with one fiber-independent hardware curve
  :math:`H`;
* :math:`H` is zero in the telluric cores, so it includes the paper's atmosphere (LBLRTM, Kitt
  Peak, airmass 1.3, 5 mm precipitable water vapour).

``Telescope.throughput_cascade(wavelength_nm, path="star"|"sky")`` lays :math:`H\,\eta_{fib}` out
as the paper's stages. The wavelength-independent ones are quoted in the paper and shipped as
``lfast_etc.telescope.CHOI_STAGES``: 5.1% obscuration by the prime-focus corrector and spiders,
a 5% allowance for laser-ablation damage at the fiber puck, 92% Fresnel transmission for each of the
two circular fiber segments, 78.5% for the fiber combiner (microlens, dichroic, imaging lens,
rectangular output fiber) and four 1% miscellaneous losses. The wavelength-dependent remainder,
mirror reflectivity times the MgF2-coated corrector (8 surfaces, 74-89%) and bulk times fiber
attenuation over 62 m, is recovered as the residual :math:`H / T_{atm} / 0.575`; it comes out at
0.70-0.74 over 550-1550 nm, falling to 0.60 at 1750 nm and 0.34 at 400 nm, which is what
aluminium, MgF2 and silica Rayleigh scattering should give, so the budget is arithmetically
self-consistent. The atmosphere stage uses the SkyCalc transmission (airmass 1.3, 2.5 mm PWV)
as a proxy for the paper's LBLRTM curve, so the residual absorbs the difference between the two
atmospheres, mostly in the water bands and below 450 nm. ``LFASTETC.throughput_cascade()`` appends
the spectrograph optics, slit and QE, and ``plot_throughput_cascade()`` draws the cumulative
curves like the paper's Figure 11. At 550 nm on the Bench the star path runs 0.85 (atmosphere),
0.95, 0.70, 0.405 (injection), 0.95, 0.85, 0.785, 0.96, 0.30 (spectrograph), 0.75 (QE) to 2.2%
end to end at the design seeing.

Two open points for the LFAST team. (i) ``Telescope.diameter_m = 0.726`` follows the reference
notebook, which says the 15.5 cm obscuration is already in the budget; it is (the 5.1% stage), but
0.726 m is 8.7% less area than the 0.76 m clear aperture of Angel et al. (2022), so either the
obscuration is counted twice or 0.726 m is a polished clear aperture not stated in the papers.
(ii) Separating the instrument-only curve from the LBLRTM transmission would remove the proxy
atmosphere here and fix the double attenuation of the sky path (#32).

.. _lsf:

Line-spread function and detector pixels
----------------------------------------

The reference notebook averages the source over each resolution element (a top hat of width
:math:`\lambda/R`) and the sky over the SkyCalc samples inside it: a boxcar, critically sampled,
with no instrumental profile. A narrow line then lands in one bin, and anything drawn through the
bins turns it into a triangle. Since ``LFASTETC(lsf=...)`` (default ``"gaussian"``) the
calculation runs the way a spectrograph does:

1. **Fine working grid.** ``oversample`` (8) samples per detector pixel on a geometric grid,
   padded on both sides so the kernel never meets an edge. The detector pixel grid is
   :math:`\lambda_{k+1} = \lambda_k (1 + 1/(R\,p))` with :math:`p` = ``pixels_per_resel``, from the
   first resel wavelength, so pixel :math:`p\,j` is centred on resel :math:`j`.
2. **Densities.** The source photon flux (lines bin-averaged over the fine step, so a line narrower
   than a fine sample still keeps its equivalent width) times the collecting area, the throughput
   and the QE gives an electron-rate density in e\ :sup:`-` s\ :sup:`-1` nm\ :sup:`-1`; the
   SkyCalc radiance (bin-averaged, nearest sample below the table's R=20,000) times the
   fiber solid angle and the extended-source throughput gives the sky's.
3. **Atmosphere.** :math:`K_{opt}` ships with the paper's atmosphere at 1 nm sampling, far coarser
   than any resel. On the fine grid :math:`K_{opt}` is divided by the SkyCalc transmission
   box-averaged over 1 nm (floored at 0.2 so telluric cores do not blow up) and multiplied by the
   resolved SkyCalc transmission, so telluric lines have the sky table's resolution instead of
   1 nm (the workaround for #32; the two atmospheres differ in PWV, so the swap is approximate in
   the water bands). Samples where :math:`K_{opt} = 0` stay zero-throughput.
4. **Convolution** with the LSF, a kernel of constant width in :math:`\ln\lambda` since the grid is
   geometric: ``"gaussian"`` has FWHM one resel (:math:`\lambda/R`); ``"tophat"`` is the fiber image
   on the detector, a top hat ``pixels_per_resel`` wide blurred by the ``BLUR_SIGMA_PX`` camera
   blur of :ref:`aperture`.
5. **Integration** of the convolved densities over each detector pixel (``result.pixel``, rates
   per *extracted* pixel with the ``spatial_px`` pixels of the aperture summed in) and over each
   resolution element (the per-resel API; a resel is the sum of its pixels, half of each end pixel
   for even ``pixels_per_resel``). A pixel or resel is invalid as soon as one of its fine samples
   has zero throughput, the same neighbour-zeroing as ``Telescope.kopt`` (#12), so no bin is left
   on a :math:`10^{-6}` wing of a telluric core with an absurd exposure time.

The per-resel noise model is unchanged, so for a smooth source the resel numbers move by about
:math:`10^{-4}` (source) and :math:`10^{-3}` (sky, now bin-averaged rather than nearest-sampled at
R > 20,000); narrow lines and airglow keep their equivalent width but get the instrument's width.
Per pixel, ``snr`` is :math:`N_k t / \sqrt{N_k t + s\,(N_{sky} + D)\,t + s\,n_{exp}\,RN^2}` with
:math:`s` = ``spatial_px``, which for a continuum source is the resel SNR over
:math:`\sqrt{p}`; ``exptime`` per pixel is solved per pixel for that equivalent target
(the resel's time on a continuum, smooth across a sky line);
``PixelResult.simulate`` scatters each pixel by a Gaussian draw of its own variance.
``lsf=None`` (and any ``grid="uniform"`` run) is the reference boxcar with no pixel view.

Templates set the ceiling: the Pickles library is sampled at 5 A (R of a few thousand), the
SkyCalc table at R=20,000, so on CSHELL at R=43,000 stellar lines are template-limited and airglow
lines are the table's shape convolved again; a higher-resolution sky table (SkyCalc serves up to
R=10\ :sup:`6` through ``skycalc_cli``) and PHOENIX HiRes spectra (Husser et al. 2013) would lift both.

.. _seeing:

Seeing
------

The shipped :math:`K_{opt}` and :math:`\eta_{fib}` curves are for one seeing (Choi et al. 2026;
the value is not stated in the data, and ``Telescope.seeing_ref_arcsec = 1.0`` is a placeholder
until it is confirmed). ``Telescope(seeing_arcsec=s)`` rescales the point-source throughput by the
geometric fraction of a seeing disc of FWHM :math:`s` that falls inside the 1.48 arcsec fiber,
relative to the same fraction at the reference seeing (#14):

.. math:: K_{opt} \to K_{opt}\,\frac{E(s(\lambda))}{E(s_{ref}(\lambda))}, \qquad
   E_{\rm Moffat}(s) = 1 - \left[1 + (r_f/\alpha)^2\right]^{1-\beta}, \quad
   \alpha = \frac{s}{2\sqrt{2^{1/\beta} - 1}},

with :math:`r_f` the fiber radius, :math:`\beta = 3.5` by default (``moffat_beta``; 4.77 for pure
Kolmogorov turbulence, 2.5 for profiles with strong wings) and a Gaussian alternative
(``seeing_psf="gaussian"``). The seeing is scaled with wavelength as :math:`\lambda^{-1/5}`
from its 500 nm value. The sky, which fills the fiber whatever the seeing, is unchanged. The
model is geometric (no diffraction, no focal-ratio degradation), so it is a *relative* correction
and only as good as the reference seeing. The 1.0 arcsec default is the seeing Choi et al. (2026) assume: a Moffat with
:math:`\beta = 4.765`, convolved with the mirror-figure PSF, wind shake and a 0.5 arcsec vibration
kernel, and integrated over the fiber. The shipped :math:`\eta_{fib}` (0.405 at 550 nm) is 0.64
of a bare 1 arcsec Moffat coupling (0.636); the difference is that non-seeing blur. The default
``seeing_psf="choi"`` therefore does not scale a bare disc: ``scripts/build_seeing_table.py``
fits, at each wavelength, a Gaussian non-seeing kernel (FWHM 1.0-1.4 arcsec) and a grey floor to
reproduce both shipped curves (18 and 50 um fibers) at 1 arcsec, then tabulates
:math:`E(s)/E(1'')` for seeing 0.4-3.0 arcsec. Because the non-seeing blur dominates part of the
image, the seeing dependence is gentler than the bare disc gives: at 550 nm, 1.5 arcsec costs 0.69
(bare Moffat 0.62), 2.0 arcsec 0.49 (0.40), and 0.8 arcsec gains 1.15 (1.20); at 1650 nm the
factors are 0.78, 0.60 and 1.09. The 50 um fiber keeps 0.83 at 2 arcsec. ``seeing_psf="moffat"``
and ``"gaussian"`` remain available as the bare discs; ``implied_seeing_ref()`` (1.47 arcsec)
is the bare-disc upper limit. Seeing outside the table is clamped to its edges. ``Telescope.plot_fiber_coupling()`` draws
:math:`E(s)` for both shapes.

Known limitations
-----------------

Placeholders, not measurements. These set the absolute depth and nothing in a result flags them:

* Spectrograph efficiency :math:`S_{opt}` (0.30 Bench, 0.10 CSHELL) and the CSHELL slit
  throughputs (0.75 and 0.50) are placeholders. At 550 nm the Bench loses 70% of the light here.
* QE is flat per instrument (0.75 Bench, 0.80 CSHELL). Pass a callable ``qe(wavelength_nm)`` for a
  curve; it must return values in [0, 1].
* The Bench presets other than ``bench_r1800`` are scalings of that one configuration from the WIYN
  table, not LFAST measurements. They stop at 870 nm, where the combiner dichroic starts to hand
  over to the infrared arm and the flat QE stops being defensible.
* Pixels per resolution element: the Bench presets use 2.2 px along the dispersion (reference
  notebook). The WIYN STA1 dispersion for the anchor configuration implies about 4.4 px at 1x1
  binning, which would cost 0.1 to 0.3 mag at the faint end. Unresolved until the binning and the
  projected fiber image are confirmed; override ``pixels_per_resel`` to bracket it.
* The fiber-image height (``fiber_image_px``) defaults to a circular image; the measured 1x1 value
  is still needed from the LFAST team, and the reference seeing of the throughput curves is a
  placeholder (see :ref:`aperture` and :ref:`seeing`).
* Full wells are the WIYN STA1 value (87,500 e-) for the Bench and 55,000 e- for CSHELL (Brown et
  al. 2026, Table 1: the 1%-linear well at the default bias; up to 234,000 e- at higher bias).

Noise model:

* Howell's equation only: source, sky, dark and read noise. No sky-subtraction noise, scattered
  light, flat-field or other systematic floor, so very high SNR values are photon-limited ideals.
* Reads shorter than ``Instrument.min_exptime`` (8 s Fowler minimum for CSHELL) are flagged in
  ``ETCResult.below_min_exptime``; the read noise is not adjusted and read-out dead time is not
  charged. ``read_plan`` reports whether a split into reads is feasible.
* With the 50 um fiber the point-source path still carries the 78.5% combiner loss in
  :math:`K_{opt}`, although that fiber is modelled as bypassing the combiner.

Sky and atmosphere:

* One sky table: grey time (moon up), airmass 1.3, sampled at R=20,000; no airmass or moon-phase
  model beyond a scale factor (see :doc:`sky` for a dark-time proxy). For the CSHELL presets
  (R > 20,000) airglow lines are pre-smoothed to R=20,000; regenerate a finer SkyCalc table for
  line-level work.
* The atmosphere inside :math:`K_{opt}` (LBLRTM, 5 mm PWV, 1 nm sampling) is replaced by the
  SkyCalc one (2.5 mm) on the fine grid of the line-spread-function path, so telluric lines in the
  source are resolved only to the sky table's sampling, and deep bands are approximate.

Sources and lines:

* Blackbody, power-law and flat shapes are built in; anything else is a user spectrum
  (``Source.from_arrays``). Magnitudes use box bandpasses with scalar zero points, so a catalogue
  magnitude in a real filter can differ by several hundredths.
* The default ``lsf="gaussian"`` convolves source and sky with a Gaussian of FWHM one resel; the
  line shape is assumed, not measured. With ``lsf=None`` lines are only averaged over the resel
  (equivalent width preserved).
* :math:`K_{opt}` is sampled every 1 nm. Samples below ``KOPT_EPS = 1e-6`` (687, 761, 1129 nm,
  the 1336-1424 nm water band, 1797 nm) are treated as exactly zero, and so is every wavelength
  whose interpolation interval touches such a sample, so a telluric core is NaN regardless of
  where the bin centres fall (#12). Small but finite samples (the 687 nm B-band wing, 950 nm)
  still give large, finite exposure times.
* ``grid="uniform"`` samples the band every ``step_nm`` but every bin stays one resel wide, so
  it over- or undersamples; it exists for plotting on a regular grid, not for summing counts.
