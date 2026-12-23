# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

| Release workflow: |
| --- |
|  **1.** Fill in the [Unreleased] section below. |
|  **2.** Rename [Unreleased] -> [X.Y.Z] - YYYY-MM-DD and add a fresh [Unreleased]. |
|  **3.** Commit the changelog: git commit -m "update CHANGELOG for vX.Y.Z" |
|  **4.** Run: bumpver update --patch   (or --minor / --major). This commits the version bump in `__init__.py` and creates a local tag. |
|  **5.** Push: git push origin main && git push origin --tags |

> **Note:** pre-release tags are marked as vX.Y.Z-lw for "light-weight" on GitHub;
> the `-lw` tag suffix was used for pre-stable releases and dropped from v0.4.0 onwards.

## [Unreleased]

### Added
- `galapy.AGN_core`: new sub-package hosting the AGN emission models, installed
  by `setup.py` as `galapy.AGN_core`. It contains:
  - `Fritz2006`: the templated model previously implemented by
    `galapy.ActiveGalacticNucleus.AGN`, moved here and renamed (see *Changed*).
  - `Panchromatic`: a new, fully analytical and self-consistent AGN model,
    recommended for fitting. It sums an accretion disc (piecewise power law
    with a big-blue-bump modification `delta` and a viewing-angle dependence
    `theta_view`), its attenuation by the torus (half-aperture `Delta`,
    extinction `EBV`), the dust emission of the torus and of the polar dust
    (hot-dust temperature `TH`), radio
    jets (radio loudness `RL`) and, when `do_Xray = True`, the X-ray corona,
    a cut-off power law normalised through a bolometric correction. All the
    components scale
    with the bolometric luminosity `Lbol`, in solar luminosities (default
    `1e11`). Emission is returned in L☉/Å, like `Fritz2006`.
- `galapy.ActiveGalacticNucleus.AGN`: now a thin dispatcher,
  `AGN(lgrid, model = 'Fritz2006' | 'Panchromatic', **kwargs)`, forwarding
  `set_parameters`, `emission` and `__call__` to the selected model. `model`
  defaults to `'Panchromatic'`, consistently with `GXY` and `galapy-fit`. An
  unknown `model` raises `RuntimeError`; the choice is recorded in
  `params['model']`.
- `galapy.Galaxy.gxy_params_defaults`: the Panchromatic parameters
  `agn.Lbol` (log-prior `[6.5, 14.5]` in L☉), `agn.theta_view`, `agn.delta`,
  `agn.TH`, `agn.Delta`, `agn.EBV` and `agn.RL`, with LaTeX labels.
- `galapy.Galaxy.GXY.get_fAGN()`: the AGN fraction for either model — the
  `fAGN` parameter for `Fritz2006`, and `Lbol / (Lbol + L_stellar)` (stellar
  luminosity integrated over the wavelength grid) for `Panchromatic`; `0.0`
  when the galaxy has no AGN.
- `galapy-fit`: new `agn_model` parameter-file option selecting the AGN model
  (`'Fritz2006'` or `'Panchromatic'`), read by `_expand_hyperpar` and passed
  through each job to `initialize` exactly like `sfh_model`. It can also be
  overridden per entry of the `models` list, e.g. to compare the two AGN
  models through their Bayes factor; output files of such runs get suffixes
  like `AGNFritz2006` / `AGNPanchromatic` (omitted for variants without AGN).
- `galapy.sampling.Run.initialize` / `PipelineState.initialize`: new
  `agn_model` argument (default `'Panchromatic'`).
- `galapy-genparams`: new `--AGN_model` / `-agn` flag (`Fritz2006` or
  `Panchromatic`). The generated file sets `agn_model` and lists the
  parameters of the chosen model only; without the flag it sets
  `agn_model = 'Panchromatic'` and lists the parameters of both models. The
  catalogue template documents `agn_model` among the per-variant overrides
  and shows an example comparing the two AGN models.
- `galapy.sampling.Sampler.Sampler.run_sampling`: new `print_summary`
  argument (default `True`) to silence dynesty's end-of-run summary.
- `galapy.analysis.plot.sed_components` and `sed_flux`: extra keyword
  arguments are forwarded to `matplotlib`'s `plot` (defaults `ls = '-'`,
  `lw = 1.5`).
- `galapy.analysis.plot.clr_agn`: a pastel colour list for the AGN
  components (accretion disk, dust, X-ray, radio, plus one extra colour),
  distinguishable from each other and from the first 8 colours of `clr` also
  for colour-blind readers.
- `c++/utl/include/utilities.h`: templated `utl::sigmoid( x, k )`.
- Tests: `Test_Agn.py` ported to the new dispatcher, with reference values
  guarding the Fritz2006 emission, `test_agn_invalid_model`, and a Panchromatic
  suite (construction, parameters, `set_parameters`, emission reference values
  at 20 wavelengths). `Test_Run.py` covers both AGN models through `agn_model`,
  the per-variant override, the output suffixes and the old-parameter-file
  warning. `Test_Gxy.py` (previously imports only) checks `GXY.get_fAGN` for
  no AGN, Fritz2006, and Panchromatic at known `Lbol / L_stellar` ratios.

- `Panchromatic`: seven options, fixed during a fit.
  - `fsc` (default 0.01) is the fraction of the disk light intercepted by the
    torus and the polar dust that is scattered isotropically into every line
    of sight. A type-2 view (88.6°) then shows at 2500 Å about 0.3% of the
    disk emission of a type-1 view (30°), for `Delta` = 40° and `EBV` = 0.02;
    the scattered light is 0.2–0.5% of the unattenuated direct disk,
    increasing with `EBV`, as in heavily reddened quasars (mean 0.26%, range
    0.02–1.5%; Stepney et al. 2026). It is taken from the energy re-emitted
    by the dust.
  - `N0` (default 10) softens the edge of the torus with the escape
    probability of a clumpy torus (Nenkova et al. 2008),
    P = exp[−N0 exp(−(π/2 − θ)² ln N0 / Δ²)], equal to e^−1 at θ = π/2 − Δ,
    so that the observed disk changes continuously with `theta_view` and
    `Delta`. `N0 = None` restores the sharp edge.
  - `fhot` (default 0.45), `tau_hot` (default 3.0) and `eps_warm` (default
    5) set the hot-dust share of the torus emission and the anisotropy of
    the torus emission (see *Changed*); with `eps_warm = numpy.inf` and
    `sil_abs = 0` the warm torus emission is isotropic.
  - `sil_abs` (default −0.75, non-positive) sets the silicate absorption of
    the warm torus emission and `sil_ret` (default 0.45, in [0, 1]) the
    fraction of the absorbed band energy re-emitted in the bands (see
    *Changed*). `sil_abs = 0` removes the silicate features of the warm
    torus emission; the hot dust keeps those of its optical depth
    (`tau_hot`). `sil_ret = 1` conserves the energy at every wavelength.
- `galapy-fit`: new `agn_kwargs` parameter-file option, a dictionary of
  keyword options passed to the AGN model (e.g. `fsc`, `N0`, `fhot`,
  `tau_hot`, `eps_warm`, `sil_abs`, `sil_ret` for `Panchromatic`). It can be
  overridden per entry of the `models` list. `initialize` and
  `PipelineState.initialize` take the same `agn_kwargs` argument. The
  generated parameter files set `agn_kwargs = {}` and list the Panchromatic
  options.

### Changed
- **Breaking:** `GXY(do_AGN = True)` now builds a `Panchromatic` AGN by
  default (`agn = None` resolves to `{'model' : 'Panchromatic'}`). The
  Fritz+2006 templates are selected with `agn = {'model' : 'Fritz2006'}`, or
  `agn_model = 'Fritz2006'` in the parameter file.
- **Breaking:** parameter files without `agn_model` now get the Panchromatic
  model. When such a file has `do_AGN = True` (top-level or in any `models`
  variant not setting its own `agn_model`), `galapy-fit` raises a
  `FutureWarning` stating the new default and how to restore Fritz2006. It is
  emitted with an `always` filter, so Python's once-per-location registry
  never hides it.
- **Breaking:** the Fritz+2006 class is now `galapy.AGN_core.Fritz2006`,
  built from the whole wavelength grid, `Fritz2006(lgrid, ...)`, instead of
  its limits `(lmin, lmax, ...)`. `emission` is kept as an alias of the new
  `__call__`.
- `galapy.Galaxy.GXY`: the AGN is built on the full wavelength grid
  (`self.csp.l`). Only `Fritz2006` receives the dust luminosity as reference
  luminosity; `Panchromatic` is normalised by its own `Lbol`.
- AGN emission units: every model returns luminosity per unit wavelength in
  L☉/Å, and the `AGN` wrapper applies no unit conversion.
- `Panchromatic`: `Lbol` is expressed in solar luminosities (previously
  erg/s; default `1e11` instead of `1e44`). The `agn.Lbol` prior is
  `[6.5, 14.5]` (log L☉) in both `gxy_params_defaults` and the
  `galapy-genparams` template — the same physical range as the former
  `[40, 48]` in erg/s.
- `Panchromatic` dust emission. The disk luminosity absorbed by the torus
  and the one absorbed by the polar dust are re-emitted separately:
  - the torus re-emits as warm dust (the mid-IR power law) plus hot dust, a
    black body at `TH` carrying the fraction `fhot` of the torus emission and
    switched off at 4×10^5 Å [40 μm]. `TH` therefore changes mostly the
    near-IR: over 800–2000 K the dust beyond 2×10^5 Å changes by at most
    0.05 dex;
  - the torus emission is anisotropic. The hot dust is seen unobscured on
    lines of sight with a direct view of the inner torus (probability
    P(θ)), and through the torus, with optical depth `tau_hot` at 2×10^4 Å,
    on the others. Its wavelength dependence follows the polar-dust
    extinction curve in the near-IR and, beyond about 3×10^4 Å, the mid-IR
    extinction curve of Gordon et al. (2021) with its silicate bands
    (0.62 of the 2×10^4 Å value at the 9.87×10^4 Å peak). The warm torus
    emission is proportional to P(θ) + `eps_warm`. Outside the silicate
    bands both factors have unit mean over the sphere at each wavelength;
  - silicate features: the warm torus emission towards θ is multiplied by
    exp[`sil_abs` (1 − P(θ)) S(λ)], with S the profile of the 10 and 20 μm
    silicate bands of Gordon et al. (2021), unity at 9.865×10^4 Å and
    tapered smoothly around the end of the range of its fit, 3.8×10^5 Å
    (halved at 4.5×10^5 Å); the hot dust seen through the torus is absorbed
    in the same bands by its optical depth. Of the band energy absorbed over
    the sphere, the fraction `sil_ret` is re-emitted in the bands towards
    all directions, so that lines of sight with a direct view of the inner
    torus see the bands in emission; the rest heats the torus and is
    re-emitted by the warm dust, so that the energy is conserved over all
    wavelengths. The absorption through the torus can then be stronger than
    the emission towards its opening, as observed;
  - the polar dust re-emits as warm dust, isotropically and without
    silicate features: reddened AGN no longer gain near-IR hot dust.

  `fhot`, `tau_hot`, `eps_warm`, `sil_abs`, `sil_ret` and the default
  `TH` = 900 K are calibrated jointly on: the shape of the intrinsic type-1
  quasar template of Lyu & Rieke (2017, Table 4), 0.08 dex rms over
  1.5×10^4–3×10^5 Å with the silicate windows masked (type-1 average,
  `Delta` = 40°, `EBV` = 0); the ratio of the average type-1 and type-2
  SEDs of Hönig et al. (2011, Fig. 2) from 2.2×10^4 to 1.6×10^5 Å, against
  the ratio of the model averages over the type-1 and type-2 directions for
  `Delta` = 30°, the geometry of their 1:1 type ratio; and the median
  10 μm silicate strengths of Nikutta et al. (2009), +0.12 for type-1 AGN
  and −0.34 for type 2, for which the model gives +0.09 and −0.28 (θ
  uniform in 0–90°, `Delta` = 30–60°, `EBV` = 0.02–0.3). `TH`
  previously set the far-IR grey body, where it had almost no effect, and
  leaked into the near-IR through the smoothing window. The generated
  parameter files fix `agn.TH` to 900 K, and its default prior in
  `gxy_params_defaults` is log10 `TH` in [2.9, 3.3] (about 800–2000 K)
  instead of [2, 4].
- `Panchromatic` radio jets: an analytic spectrum, the sum of a core with
  α = 0.1, Doppler-boosted by δ^(2+α) (bulk Lorentz factor Γ = 10), and of
  isotropic lobes with α = 0.8 and `Rext` = 10 times the intrinsic core
  luminosity at 5 GHz (L_ν ∝ ν^−α). Each has a break that steepens it by
  1/2, (1 + ν/ν_b)^(−1/2), and an exponential cut-off: for the core
  ν_b = 10 GHz and ν_c = 1.5×10^12 Hz in the jet frame, both multiplied by δ,
  so that the whole core spectrum is Doppler-shifted; for the lobes
  ν_b = 20 GHz and ν_c = 10^12 Hz. The window between 10^6 and 10^10 Å, its
  smoothing and the 0.2 GHz self-absorption turnover are removed. The
  constants are calibrated on the core/lobe ratios and the radio slopes of
  3C quasars (Azadi et al. 2023), the radio slopes of Planck blazars (Planck
  Collaboration XV 2011) and the synchrotron peaks of blazars. `RL` is
  L_ν(5 GHz) towards `theta_view` over the intrinsic L_ν(2500 Å) of the disk
  seen at 30°, exactly: θ changes the shape of the radio spectrum, not its
  5 GHz luminosity. For the same `RL`, the 5 GHz luminosity is 2.0–2.3
  times the previous one on a fine grid and, on the default galaxy grid,
  3.1 times at 33° and 0.39 times at 5°, so `RL` values of earlier fits are
  not comparable. `agn_jets` no longer takes a wavelength grid, and the jet
  component of `Panchromatic` is cached for each evaluation grid; a call with
  unchanged parameters is about 1.5× faster.
- **Breaking:** the default `theta_view` of `Panchromatic` and of its
  components is 0.576 rad (33°), the average viewing angle of type-1 AGN for
  a torus opening angle of 40°, instead of 0, a view down the jet axis.
  `GXY(do_AGN = True)` without AGN parameters changes accordingly (disk, dust
  and jets); fits, which set `theta_view`, are not affected. The generated
  parameter files document that their prior, uniform in θ, gives 11% of its
  mass within 10° of the jet axis, where the jets can dominate the mid-IR,
  and the definition of `RL`; `gxy_params_defaults` describes `agn.RL` with
  the same definition.
- The default prior of the Panchromatic `agn.RL`, in `gxy_params_defaults`
  and in the generated parameter files, is log10 `RL` in [2, 6] instead of
  [2, 4]: lobes like those of 3C quasars need `RL` ≈ 1.1×10^4 at 33° and
  ≈ 5×10^4 at 10°.
- The generated parameter files fix the opening angle of the Panchromatic
  torus, `agn.Delta`, to 0.7 rad (40°): with both `agn.Delta` and
  `agn.theta_view` free, a fit does not tell type-1 from type-2 AGN
  reliably. To free it, use `( [0.0, 1.57], False )`.
- `Panchromatic`: the transitions between the power-law regimes of the disk
  and of the dust are smooth steps with the same central slope as before but
  Gaussian tails (`scipy.special.ndtr`), which vanish faster than any power
  law: a regime no longer leaks into the others and no truncation is needed.
- `Panchromatic`: the disk and dust templates and the energy-budget integrals
  are built on an internal wavelength grid (10^−3–10^12 Å, 2001 points), and
  the factors that do not depend on the parameters are cached for each
  evaluation grid. A call with unchanged parameters is about 3× faster. The
  disk normalisation no longer depends on the caller's grid.
- `Panchromatic` X-ray corona: an analytic spectrum,
  λL_λ ∝ E^(2−Γ) exp(−E/E_cut) Φ[log10(λ_cut/λ)/0.3], with Γ = 1.8,
  E_cut = 300 keV and Φ the standard normal cumulative distribution,
  normalised once on its own grid so that L(2–10 keV) = L_bol/K_X(L_bol).
  Towards long wavelengths it declines smoothly around λ_cut = 125 Å
  [0.1 keV], where it is half the power law, instead of being cut at 50 Å
  and smoothed on the grid of the model: the power law now extends to the
  soft X-rays (0.95 of it at 0.3 keV), and the corona carries 0.44 `Lbol` at
  10^44 erg s⁻¹ instead of 0.41. It adds to `Lbol`, which, as in Duras et
  al. (2020), does not include it. `agn_xray` no longer takes a wavelength
  grid nor the `theta_view` and `isotropic` arguments, which had no effect;
  a `norm` other than `'bolometric'` raises `ValueError`. The corona of
  `Panchromatic` is cached for each evaluation grid.
- `galapy.analysis.plot`: text and mathematics are typeset in a Times serif
  font (`font.family = 'serif'`, first available among Times New Roman,
  Times, Nimbus Roman, Liberation Serif and STIX, falling back to DejaVu
  Serif; `mathtext.fontset = 'stix'`).
- `requirements.txt`: adds `tqdm` and `pytest`, aligning it with the
  `dependencies` of `pyproject.toml`, plus `pytest` for the test suite.

### Fixed
- `Panchromatic` X-ray corona: the grids of the default SSP library
  (parsec22.NT, and parsec22.NTL) have no point between 1.24 and 6.2 Å
  [2–10 keV], so its normalisation divided by zero:
  `GXY(do_AGN = True, do_Xray = True)` had 189 infinite values out of 1562,
  between 1 and 1415 Å, and `photoSED` returned non-finite GALEX and SDSS
  fluxes. On the other grids the 2–10 keV luminosity depended on the grid
  (0.648 of the requested one with bc03.basel.chab, 0.955 with
  parsec22.NT.refined), and so did the shape: the smoothing, whose width was
  set by the mean spacing of the grid, extended the corona to about 1700 Å
  and smeared the 300 keV cut-off (×13 at 2 MeV), while on fine grids the
  corona was truncated to zero beyond 791 Å. The corona is now exact and
  independent of the grid (see *Changed*).
- `Panchromatic` radio jets: the 5 GHz luminosity was 0.44–0.50 of the one
  requested by `RL` on a fine grid (the normalisation divided by 1.5 instead
  of multiplying, and the smoothing removed the rest), and it depended on the
  wavelength grid and on the SSP library: on the default galaxy grid it was
  2.6 times the requested one at 5° and 0.33 times at 33°. The emission at
  wavelengths longer than 10^9 Å was set by the edge of the window and by the
  grid, and the core breaks did not follow the Doppler shift. The jets are
  now exact and independent of the grid (see *Changed*).
- `Panchromatic` dust emission: above 4×10^5 Å [40 μm] λL_λ decreases as
  λ^−4.5, the Rayleigh–Jeans tail of a modified black body with emissivity
  index β = 1.5 (Mullaney et al. 2011). The code used the exponent of F_ν
  instead of that of νF_ν, i.e. β = 0.5, and the far-IR decreased too slowly.
  The grey body was also joined to half of the mid-IR power law at 4×10^5 Å;
  the join is now continuous.
- `Panchromatic` energy budget: the dust template integrated to 1.11–1.35
  (depending on `TH`) instead of 1, so the dust re-emitted more than the disk
  luminosity absorbed by the torus and the polar dust. The template is now
  normalised, and the absorbed luminosity is integrated on an internal
  wavelength grid rather than on the caller's (it depended on the grid and on
  `lstep`): the luminosity leaving the AGN equals `Lbol`.
- `Panchromatic` polar-dust extinction: the Prévot et al. (1984) SMC table is
  E(λ−V)/E(B−V) but was used as A_λ/E(B−V), so there was no extinction above
  5292 Å. R_V = 2.74 (Gordon et al. 2003) is now added. Below 1275 Å the curve
  was extrapolated linearly in log λ (A_λ/E(B−V) = 125 at 12.5 Å); it now
  rolls over smoothly to a constant 24, of the order of the values of SMC dust
  models between 700 and 1000 Å. Above
  5291 Å it follows the SMC dust-model curve used by CIGALE (Yang et al. 2022).
- `Panchromatic`: `delta` had no effect on the disk; it now changes the slope
  of the disk between 1250 and 5×10^4 Å, as documented.
- `Panchromatic`: type-2 SEDs had steps at 7960 Å (+0.07 dex) and 15900 Å
  (+0.5 dex, up to +2 dex at `TH` = 10^4 K), where the windows between the
  regimes of the dust template were truncated below 10^−7.
- `Panchromatic` X-ray emission: the 2–10 keV bolometric correction
  K_X(L_bol) of Duras et al. (2020, Eq. 2) used b = 11.48, the value of their
  fit as a function of L_X (Eq. 3), instead of b = 11.93. K_X was too large
  and L_X too low, by ×0.93 at L_bol = 10^10.4 L☉, ×0.84 at 10^11, ×0.66 at
  10^12 and ×0.55 at 10^13 L☉.
- Fritz2006: the default prior of `agn.fAGN` (in `gxy_params_defaults` and
  in the generated parameter files) was log10 fAGN in [−3, 3], but fAGN is
  the AGN fraction of the dust IR luminosity and values ≥ 1 are rejected, so
  half of the prior, including its centre, could never fit. It is now
  [−3, 0]. With the previous range, the evidence of Fritz2006 fits carried
  a penalty of about ln 2.
- Fritz2006: the template files write values below 10^−99 without the
  exponent letter (e.g. `1.0441-116`), and these were read as NaN. The `disk`
  attribute contained NaN wherever the disk is hidden (16979 rows of the
  library, all in the disk column); the total, which is the emission used in
  the fits, was not affected. The files are now parsed correctly.
- Fritz2006 documentation: `ia` is the angle between the line of sight and
  the equatorial plane of the torus (`ia` = 90 is face-on), and `ct` is the
  half-aperture of the dust-free cone measured from the polar axis; both were
  described with respect to the wrong reference. The listed `ia` values are
  now those of the library (0.001, 10.1, …, 80.1, 89.99).
- Fritz2006 template parameters passed as a nested `template` dictionary,
  the form `galapy-fit` builds from the `agn.template.*` keys of a parameter
  file, were ignored: the model kept the default template (`ct` 40, `al` 0,
  `be` −0.5, `ta` 6, `rm` 60, `ia` 0.001) whatever the parameter file said,
  while `GXY.params` reported the requested values. `Fritz2006` and its
  `set_parameters` now accept `template = {...}`, and the parameters of the
  AGN wrapper are copied from the model after every update.
- `GXY.dump` did not store the AGN options that are not model parameters
  (the options of `Panchromatic`, i.e. the `agn_kwargs` of `galapy-fit`),
  so a model rebuilt from a results file
  (`Results.get_model`, `GXY.load`) used the default physics. Both models now
  expose an `options` property, also available on `AGN`, and `GXY.dump`
  stores it with the parameters. Together with the previous entry, a Fritz2006
  model rebuilt from a dump now also keeps its template.

### Internal
- Merge of `devel` (v0.6.2 and later) into `AGN`; how the conflicts were
  resolved:
  - Log-evidence: the AGN branch's `Sampler.return_logz_logzerr` and the
    `sample_logz` / `sample_logzerr` arrays stored by `Results` (the whole
    dynesty evidence trace) are dropped in favour of `devel`'s
    `Sampler.log_evidence()`, which stores scalar `logz` / `logzerr`, also
    covers nautilus, and is already serialised by `Results`.
  - `Results`: `devel`'s `derived` / `store_quantities` machinery replaces the
    AGN branch's hard-coded arrays of derived quantities.
  - `Sampler.run_sampling`: `devel`'s unified `sampling_kw` signature and
    `if/elif` dispatch, plus the AGN branch's `print_summary` (third position,
    so positional calls are unaffected).
  - `galapy-fit`: `devel`'s job expansion (`_expand_hyperpar` →
    `PipelineState`) replaces the AGN branch's `_run`, whose optional
    `nwalkers` / `nsamples` handling it already covers.
  - `galapy-genparams`: both `--catalogue` and `--AGN_model` are kept. The AGN
    placeholders of the template are renumbered (`{4}`, `{5}`), because
    `{2}` and `{3}` are the observation and `run_id` blocks on `devel`.
  - `agn_model` was written into generated parameter files but read by
    nothing, so every fit silently used the `GXY` default. It is now wired
    through the jobs (see *Added*), and `-agn` omitted no longer writes
    `agn_model = 'insitu'` (a copy-paste from the SFH block).
  - `gxy_params_defaults['agn.Lbol']` still had the erg/s prior `[40, 48]`
    after `Lbol` moved to solar luminosities; aligned to `[6.5, 14.5]`.
  - `Test_Run.py`: ported to the `PipelineState` API (`state.model`,
    `state.handler`, `loglikelihood(par, state)`). Fritz2006 tests select the
    model with `agn_model = 'Fritz2006'`, since passing
    `gxy_kwargs = {'agn' : ...}` now collides with the `agn` argument that
    `initialize` builds itself.
- Code comments, docstrings and tests no longer mention version history,
  branches or how changes were made. Code kept only for backward
  compatibility is marked `kept for backward compatibility
  (version<=vX.Y.Z)`, with the last release that needs it, so that it can be
  reviewed for removal. The tests comparing the built-in likelihood with its
  formula up to v0.6.2 are removed (`tests/Test_Likelihood.py`).
- Tests: the Panchromatic reference emission in `Test_Agn.py` is recomputed;
  new tests check K_X against Duras et al. (2020, Eq. 2), the Rayleigh–Jeans
  slope of the dust emission (λL_λ ∝ λ^−4.5 for β = 1.5), energy
  conservation over all directions (integrated over the sphere
  independently of the model's own quadrature), that a type-2 view of the
  disk is scattered light only, the anisotropy of the dust emission, that
  `EBV` does not change the hot dust, that `TH` changes only the near-IR, the
  validation of the options, that cached and freshly built models agree for
  any sequence of parameter changes, the effect of `delta`,
  A_V/E(B−V) = R_V, the absence of steps in the spectrum, the continuity of
  the observed disk across the torus edge, the independence of disk and dust
  from the caller's grid, and that the default `fAGN` priors stay below 1
  (`Test_Run.py`). `Test_Run.py` checks that `agn_kwargs` reaches the AGN
  model, its per-variant override, and its default for parameter files
  without it. `Test_Agn.py` also checks that, with `sil_ret = 1`, the
  silicate absorption only redistributes the warm torus emission between
  directions at every wavelength and that the 10 μm band is in emission
  face-on and in absorption edge-on; that, with `sil_ret = 0`, the absorbed
  band energy reappears face-on with the shape of the warm-dust template
  and the band deepens with |`sil_abs`| through the torus; the energy
  conservation for several values of `sil_abs` and `sil_ret`; that the
  hot-dust optical depth follows the Gordon et al. (2021) curve beyond
  3×10^4 Å and that its bands are tapered around 4.5×10^5 Å; and that
  `GXY.dump` and `GXY.load` keep
  the AGN options and the Fritz2006 template, and that nested `template`
  parameters select the Fritz2006 template. For the jets, `Test_Agn.py`
  checks that `RL` is exact at several viewing angles, that the jets do not
  depend on the caller's grid, that the core spectrum is Doppler-shifted as a
  whole, that the core dominance decreases with the viewing angle and that
  the default AGN has a negligible jet contribution at 2.4×10^5 Å; the cache
  test also compares the jets and the X-ray corona and keeps each grid for
  several steps, the
  test against steps extends to 10^11 Å, and the reference emission is
  checked at the default viewing angle up to 10^11 Å and down the jet axis.
  For the X-ray corona, `Test_Agn.py` checks that L(2–10 keV) is
  `Lbol`/K_X, that the corona does not depend on the caller's grid, also
  without points in the 2–10 keV band, that it is half the power law at
  125 Å and has no steps, the `do_Xray` and `norm` options and the pickle
  round trip, and that a galaxy with the AGN and the X-ray has a finite SED
  and finite UV and optical fluxes with the default SSP library.

## [0.6.3] - 2026-12-07

### Added
- `Results.add_property` takes two new optional arguments, `label` (the
  LaTeX symbol, without `$`) and `log` (whether to draw the quantity on a
  log10 axis): a string and a bool for a single function, or dictionaries
  keyed by name when adding several. They are stored on the `Results` object,
  saved and reloaded with it (`dump`/`load`, HDF5 and pickle), and used by
  `corner_derived` as the defaults for the custom quantities, so their
  `labels`/`log_scale` no longer have to be repeated at every call. The
  `labels` and `log_scale` arguments of `corner_derived` still take
  precedence. The lightweight HDF5 output stores no derived quantities, so
  neither the custom ones nor their settings survive it.
- New `aux_data` hyperparameter in the observation block of the parameter
  file: data of the object beyond photometry (e.g. an external stellar-mass
  estimate and its error) for a custom likelihood to use. It is a dictionary
  of numbers, booleans, strings or arrays of numbers/booleans, with NaN
  flagging a missing value; the likelihood reads it as `state.data.aux`. It is
  stored with the observation (`Observation.aux`) and therefore saved in every
  results file, full or lightweight, so each fit keeps a record of the data it
  used. In a catalogue run every value holds one entry per source, in the
  order of the rows of `fluxes`, and each source receives its own entry (by
  position, also from a pandas column). This replaces binding per-object data
  with `functools.partial`, which still works but records nothing and, in a
  catalogue run, applies the same values to every source. `aux_data` cannot
  be set per entry of `models`, and providing it with the built-in likelihood,
  which ignores it, triggers a warning. `Observation`, `initialize` and
  `PipelineState.initialize` accept it as `aux`/`aux_data`. Results files
  without auxiliary data stay readable by v0.6.2; galapy 0.6.2 cannot load a
  file that has them (HDF5 files fail in `load_results` with "unexpected
  keyword argument 'aux'"; pickled `Results` load, but fail in
  `get_observation` and in the plots that use it).
- `galapy-fit` evaluates a custom likelihood once at the centre of the prior
  before sampling each object, so that a likelihood that raises (e.g. reading
  an `aux_data` entry the parameter file does not provide) stops the run with
  an error naming the likelihood and the object, instead of failing inside the
  sampler's worker processes.
- `model_comparison.bayes_factor` also compares the data the two runs were
  fitted to, when given two `Results` objects, and warns if the bands,
  fluxes, errors, upper limits or auxiliary data differ (NaN equals NaN).
  Before, two runs of the same likelihood function on different data were
  compared silently.

### Changed
- `Results.add_property` now rejects names that would break the object or
  its files: names used by the `Results` object itself (e.g. `weights`,
  `size`, `get_mean`) or by its `dump` dictionary (e.g. `derived`), empty
  names, and names containing `/` (which HDF5 turns into nested groups) or
  `|` (the separator of the stored-quantities list). Before, such names
  silently overwrote an attribute or produced a file that could not be
  reloaded. Names of quantities already stored can still be reused, to
  recompute them. All arguments are now checked before the per-sample
  computation starts.
- The `bayes_factor` warning for runs with different likelihoods no longer
  says that their evidences are "not comparable": two normalised likelihoods
  of the same data can be compared, but the ratio then measures the
  likelihoods as much as the galaxy models. Its docstring and the
  custom-likelihood guide state the condition (normalised densities of the
  same data, same treatment of upper limits, same units).
- The built-in log-likelihood (`Run.loglikelihood`, through
  `Statistics.gaussian_loglikelihood`) is now normalised: it always includes
  the terms `-1/2 ln(2 pi sigma^2)` of the detections and, with
  `method_uplims = 'chi2'`, of the upper limits. Up to v0.6.2 they were
  included only with a noise model. **Without a noise model, posteriors and
  best fits are unchanged, but the log-likelihood values and the
  log-evidence shift by the constant `-K`**, with `K = 1/2 sum ln(2 pi
  sigma^2)` over detections and upper limits (`'chi2'`, `'S12'`) or over the
  detections only (`'simple'`), errors in mJy. `K` depends on the flux units
  and can be tens to hundreds of nats (`K` is about -3.7 nats per band for
  errors of 0.01 mJy). Do not compare evidences of runs without a noise model made with
  v0.6.2 or earlier with those of later runs: the likelihood marker in the
  results file is unchanged, so `bayes_factor` cannot detect the mix. The
  same applies to custom likelihoods that call the built-in one. With a noise
  model nothing changes for `'chi2'` and `'S12'` (see Fixed for `'simple'`).
  Bayes factors between a variant with a noise model and one without, which
  were off by `K` (e.g. +37 nats in favour of the noise variant for 10 bands
  with errors of 0.01 mJy), are now correct.
- `Statistics.chi2_uplim` (the `'S12'` term) returns `-2 sum ln Phi(z)`, with
  `z = (limit - model) / error`, computed with `scipy.special.log_ndtr`. It
  no longer includes the factor `sqrt(2 pi) sigma`, and it stays accurate far
  in the tail, where the old expression lost precision and returned `-inf`
  for `z` below about -8.3 (a model flux more than 8.3 sigma above the
  limit).
- `Statistics.simple_uplim` returns `+inf` for a model flux above the limit,
  in the chi-square convention of the other terms (it returned `-inf`, and
  the result came out right only through the final finiteness check), and
  also rejects NaN model fluxes. New `Statistics.gaussian_deviance` (the
  normalised term of detections and of `'chi2'` limits); `f_uplims['chi2']`
  points to it.
- An invalid `method_uplims` raises `ValueError` listing the valid methods,
  from `gaussian_loglikelihood` and, in `galapy-fit`, before any job is built
  (it was a bare `KeyError` inside the workers; the intended message referred
  to undefined names).

### Fixed
- `Results` objects pickled by older versions failed in `dump`, and those
  pickled by v0.6.0 also in `corner_derived`, because they lack attributes
  added later: the list of stored quantities (v0.6.1) and the likelihood
  marker (v0.6.2). Unpickling now fills them in with the values `load`
  already uses for old HDF5 files (the nine default quantities, which v0.6.0
  always stored, and the built-in likelihood), plus empty plotting metadata.
- `model_comparison.jeffreys_scale` reported a NaN log Bayes factor as
  "Decisive evidence in favour of model 2", because NaN fails every threshold
  comparison and fell into the top category. It now raises `ValueError`.
- `model_comparison.bayes_factor` returned NaN without warning when either
  log-evidence was NaN, or when both were infinite with the same sign. It now
  raises `ValueError` in both cases. When the result is infinite (exactly one
  infinite log-evidence, or two of opposite sign) it warns that one of the
  runs has probably failed. Its docstring no longer calls
  `exp(logz1 - logz2)` the log Bayes factor.
- Importing galapy from a fresh copy on Python 3.12 or later printed
  `SyntaxWarning: invalid escape sequence` for eight docstrings with LaTeX
  markup (`\cdot`, `\mathring`, `\odot`, `\mathrm`) in
  `CompositeStellarPopulation`, `Galaxy`, `InterStellarMedium`,
  `StarFormationHistory` and `sampling.Results`. Python will eventually turn
  these into errors. The docstrings are now raw strings, or the backslash is
  doubled where a docstring already escaped others; their text is unchanged.
- A noise model with all its parameters fixed (e.g. `noise_parameters =
  {'f_cal' : 0.05}`) made the built-in likelihood raise `KeyError: 'noise'`
  at its first call, in every release since v0.0.3-lw; `Results.get_residuals`,
  `get_chi2` and `sed_residuals_res` failed the same way. The fixed values
  are now used.
- With `method_uplims = 'simple'` and a noise model, the likelihood also
  included the term `-1/2 ln(2 pi sigma'^2)` of the upper limits, whose
  errors `'simple'` does not use. The term depends on the parameters: it
  rewarded small model fluxes in the limit bands and a small `f_cal`, and was
  unbounded for limits given with zero error. Posteriors and evidences of
  such runs change.
- Upper-limit flags given as integers (e.g. `uplims = [0, 0, 1]`; the
  photometric-fit guide uses `uplims = [0]`) were used as indices, not as a mask: some bands were
  counted twice and others skipped. `Observation` and `galapy-fit` now accept
  booleans, or the integers/floats 0 and 1 (converted to booleans), and raise
  `ValueError` for anything else.
- The parameter-file template described `'S12'` the wrong way round (a
  Gaussian centred on the data integrated up to the model flux) and said
  `'simple'` gives `+infty` for an accepted model; the parameter-file guide
  called the calibration-error parameter `f_sys` (it is `f_cal`), gave
  `None` as the default `noise_model` (the generated file uses
  `'calibration_error'`) and the unnormalised `'S12'` formula. Both are
  corrected and describe the normalised terms.
- In a parameter file with several `models`, variants that differed only in
  settings not encoded in the output names (`noise_model`, `ssp_lib`,
  `galaxy_parameters`, `noise_parameters`, `noise_kwargs`) got the same
  `run_id` and overwrote each other's results files. The names now also
  encode `noise_model` (`Noise...`) and `ssp_lib` (`SSP...`) when they vary,
  and if two variants would still share a name, the index of the variant in
  `models` is appended to every variant's suffix (`obj0_m0`, `obj0_m1`, or
  `obj0_SFHinsitu_m0`, ...). Names are unchanged when only `sfh_model`,
  `do_AGN`, `do_Radio` or `do_Xray` vary; when `noise_model` or `ssp_lib`
  also vary, the names gain the corresponding part.
- `galapy-fit` silently ignored the `cosmo` hyperparameter of the parameter
  file, in every release since v0.0.3-lw: fits always used the Planck18
  cosmology (distances, hence fluxes and luminosities, and the
  age-of-the-Universe cap on `age`). Fits with `cosmo = 'Planck18'`, the
  value in the generated parameter files, are unaffected; fits with another
  cosmology were run with Planck18 instead (the results files store the
  cosmology actually used, so affected runs can be identified). The value is
  now applied to every job, and an invalid name or dictionary raises
  `ValueError` before any job is built.
- `pip install galapy-fit[doc]` could not succeed: the `doc` extra required
  `jinja>=3.0.0`, but the PyPI package named `jinja` stops at version 1.2.
  It now requires `jinja2>=3.0.0`, the package Sphinx uses (Read the Docs
  was not affected: it installs from `doc/requirements.txt`).

### Internal
- Tests: `tests/Test_Results.py` covers the `label`/`log` arguments of
  `add_property` (validation, name checks, round-trips in memory, through
  HDF5 and pickle, objects pickled by older versions) and their use in
  `corner_derived`, on a new fixture whose samples scatter, since getdist
  drops parameters without scatter.
- Tests: new `tests/Test_ModelComparison.py` covers `jeffreys_scale` (every
  band at its boundaries, the sign, ±inf and NaN, which had no tests before)
  and the non-finite inputs of `bayes_factor`.
- Tests: new `tests/Test_AuxData.py` covers `aux_data`: validation and
  canonical types in `Observation`, round-trips in memory, through HDF5 and
  through `Results`, the per-source split in `_expand_hyperpar` (model
  variants, pandas columns by position, string columns, errors), the plumbing
  through `_catalogue_worker` and `_run`, the likelihood probe, the data check
  of `bayes_factor`, and that both parameter-file templates still format and
  compile.
- Docs: the custom-likelihood guide is rewritten around `aux_data` (new
  sections on per-object data and on catalogue runs, the stellar-mass example
  reads `state.data.aux`, the independence of the external datum from the
  fitted photometry, what can and cannot be compared); the parameter-file
  guide and the templates document `aux_data` in both modes.
- Docs: item 10 of the hyperparameter list in the parameter-file guide was
  mis-indented, which made Sphinx warn and break the list.
- Docs: new guide "Comparing models: evidence and Bayes factors"
  (`doc/guides/model_comparison.rst`): the evidence and the Bayes factor, when
  two evidences can be compared, setting up the runs with `models`,
  `bayes_factor` and `jeffreys_scale`, the uncertainty of the result, a
  catalogue workflow and the posterior estimators of
  `galapy.analysis.model_comparison`, which is now also listed in the API
  reference.
- Tests: new `tests/Test_Likelihood.py` checks the built-in likelihood
  against an independent reference built on `scipy.stats.norm`, for the
  three `method_uplims` with and without a noise model, its relation to the
  v0.6.2 formula (shift by `K` without noise, unchanged with noise for
  `'chi2'`/`'S12'`), fixed noise parameters (likelihood and residuals), the
  `'S12'` tail, and the validation of `uplims` and `method_uplims`.
- Tests: `tests/Test_Run.py` covers the unique output names of model
  variants (noise model, SSP library, variants differing only in
  `galaxy_parameters` or `noise_parameters`, catalogue and empty `run_id`).
- Docs: the parameter-file guide and the template warn that keys other than
  the documented ones are silently ignored in a `models` entry (use separate
  parameter files with different `output_directory` values for other
  combinations); the guide documents the naming of variant outputs, and its
  example of a custom `cosmo` dictionary is now valid Python (it used `=`
  instead of `:`).
- CI: the GitHub Actions used by both workflows are updated to the majors that
  run natively on Node 24 — `actions/checkout` and `actions/upload-artifact`
  and `actions/download-artifact` to v7, `actions/setup-python` to v7 and
  `actions/cache` to v6 — clearing the Node 20 deprecation warnings raised
  during the v0.6.2 release build. The `FORCE_JAVASCRIPT_ACTIONS_TO_NODE24`
  environment variable is dropped along with them: it was the workaround
  keeping those actions running, and the runners force Node 24 by default
  since 2 June 2026, so it no longer does anything.
- CI: the test matrix now spans Python 3.8 to 3.14, up from 3.8 to 3.11, so
  that the interpreters the wheels are built for are also the ones the tests
  run on. Windows is no longer listed as a commented-out option: WSL is the
  supported route on that platform, and it is covered by the manylinux wheels.
  On Linux, Python 3.8 and 3.9 are tested on `ubuntu-24.04`: `ubuntu-latest`
  (Ubuntu 26.04) has no pre-built 3.8/3.9 for `actions/setup-python`.
- CI: the build workflow can also be started by hand (`workflow_dispatch`),
  from any branch, to check that wheels and sdist build before a release;
  manual runs do not publish (the PyPI upload runs on tags only).
- CI: cibuildwheel stays pinned to v3.4.1, the last series that builds
  `cp38` wheels. This also keeps CPython 3.15 out: support for it starts with
  cibuildwheel 4.x, and `h5py`, a runtime dependency, has no `cp315` wheels
  yet, so installing galapy on 3.15 would mean compiling `h5py` against a
  system HDF5 anyway.
- Packaging: `setup.py` no longer repeats metadata that `pyproject.toml`
  declares statically, which setuptools ignored: the `install_requires` list
  (the published metadata never required `pytest` or `pybind11` at runtime),
  the `entry_points` console scripts (`[project.scripts]`) and `name`. It now
  provides only the `dynamic` fields (`version`, `description`), the package
  layout and the C++ extensions, so nothing can drift out of step with
  `pyproject.toml`.

## [0.6.2] - 2026-08-07

### Added
- `galapy-fit`: new `loglikelihood` parameter-file option replacing the
  log-likelihood used to score the models. `None` (the default) keeps the
  built-in Gaussian likelihood; any callable with signature
  `(par, state, **kwargs) -> scalar` can be used instead, typically imported
  from the user's own module. Wired end-to-end through `_expand_hyperpar` →
  job → `PipelineState.loglikelihood` → the serial, parallel and catalogue
  samplers; `getattr`-guarded so older parameter files keep working.
  Documented in the `galapy-genparams` template.
- `galapy.sampling.Run._resolve_loglikelihood`: validates the custom callable
  once, in the main process, before any sampling starts — raises `TypeError`
  if it is not callable or cannot be called as `loglikelihood(par, state)`,
  and warns if it does not accept `**kwargs` or looks unpicklable (a lambda, a
  closure, or defined in the parameter file itself, none of which can be
  rebuilt by a spawned worker). `functools.partial` wrappers — the documented
  way to bind per-object data, e.g. an external stellar-mass estimate, in the
  parameter file — are seen through by the picklability checks.
- `galapy.sampling.Run.loglikelihood_name`: returns the
  `module.qualified_name` of a likelihood callable — the same string `pickle`
  uses to serialise a function by reference — used as a provenance marker.
  `functools.partial` wrappers are unwrapped, so per-object bindings of the
  same function share its marker.
- `galapy.sampling.Results.Results`: new `loglikelihood_name` attribute
  recording which likelihood produced the run, serialised in `dump`/`load` and
  in the lightweight HDF5 path. Files written before this release are read back
  as having used the built-in likelihood.
- `galapy.analysis.model_comparison.bayes_factor`: now accepts `Results`
  objects in addition to raw log-evidences, and warns when the two runs used
  different likelihoods (their ratio is not a Bayes factor about the models) or
  when both used a custom one. Raises `ValueError` when either evidence is
  `None` — emcee runs compute no evidence and cannot enter a Bayes factor.
- `doc/guides/custom_likelihood.rst`: new how-to covering the likelihood
  contract, a copy-pasteable template, the importability requirement for
  parallel runs, the validation performed by galapy, and why the likelihood
  must be held fixed across model variants.

### Changed
- `galapy.sampling.Run.PipelineState`: new `loglikelihood` argument, resolved
  and stored at construction. Every sampling path reads the likelihood from
  the state, so a custom one travels with the pickled state to the workers.
- `galapy-fit`: a `loglikelihood` key inside an entry of the `models` list now
  raises `ValueError`. The likelihood is the term carrying the data, so
  evidences computed with different likelihoods do not form a Bayes factor
  about the models — a silent scientific error, hence a hard failure rather
  than a warning.
- `requires-python` is now `>=3.8` (was `>=3.7`). Python 3.7 could not install
  galapy in any case, since `matplotlib>=3.6` requires 3.8 and
  `nautilus-sampler` requires 3.9; the declared floor merely advertised a
  version that never resolved. Support for 3.8 will be dropped in v0.7.0.
- Linux wheels are now built on `manylinux_2_28` (glibc >= 2.28) instead of
  `manylinux2014` (glibc >= 2.17). This covers Debian 10+, Ubuntu 18.10+,
  Fedora 29+ and RHEL/CentOS 8+; only distributions already out of support,
  such as Ubuntu 18.04, lose the pre-built wheel and fall back to the sdist.
  The manylinux2014 image is built on CentOS 7, EOL since June 2024, and its
  toolchain is frozen at GCC 10.2.

### Fixed
- `galapy.sampling.Run.sample`: the `nautilus` branch was left behind by the
  `PipelineState` refactor and still referenced the removed module-level
  `global_dict`, raising `NameError` as soon as a nautilus run was started.
  It now reads `state.handler`, like the other samplers.
- `galapy.sampling.Run.sample`: the `nautilus` branch never forwarded the
  `PipelineState` to the likelihood, so `loglikelihood` was called without its
  mandatory `state` argument. The state is now pre-bound to the likelihood
  with `functools.partial` through the module-level `_nautilus_loglikelihood`
  adapter, so the (possibly custom) likelihood receives `(par, state,
  **kwargs)` positionally, exactly as with dynesty and emcee.
  `likelihood_args` cannot be used for this, since nautilus wraps the callable
  with `functools.partial` and positional arguments would be prepended to the
  sampled vector (the same pitfall already documented for `prior_args`).
- `galapy.sampling.Run._sample_parallel`: `nautilus` was never wired into the
  parallel sampling path, whose dispatch only knew `dynesty` and `emcee`, so
  selecting it in a parameter file aborted the run with `ValueError: The
  sampler chosen "nautilus" is not valid` unless `galapy-fit --serial` was
  used. The same gap affected catalogue runs, which take the parallel path
  whenever more than one CPU per job is available. nautilus now gets a pool
  the way `emcee` does, and the error message lists all three samplers.
- Wheel builds failed on manylinux because `numpy` was listed in
  `[build-system] requires` while nothing in the build actually uses it: the
  extensions include `<pybind11/numpy.h>`, which needs no numpy headers, and
  the `import numpy` in `setup.py` was unused. pip therefore installed numpy
  into the build container, found no wheel for that platform, and fell back to
  compiling numpy from source with a compiler too old for it. numpy is
  unchanged as a runtime dependency.
- `.github/workflows/build-wheels.yml`: cibuildwheel updated from v2.22.0 to
  v3.4.1, which supports CPython 3.14.

### Internal
- `tests/Test_CustomLikelihood.py` (new): test suite for the custom-likelihood
  machinery — `_resolve_loglikelihood` validation and warnings,
  `loglikelihood_name` provenance (including callable instances),
  `PipelineState`/`logprob` dispatch and backward compatibility,
  `_expand_hyperpar` propagation and per-variant rejection, the
  `_nautilus_loglikelihood` adapter (argument order, equivalence with the
  built-in, picklability), the `_sample_parallel` sampler dispatch, `Results`
  marker serialisation, and `bayes_factor` warnings/errors.

## [0.6.1] - 2026-07-02

### Changed
- `galapy.internal.interp`: replaced the C++/pybind11 BST-backed `lin_interp`
  extension with a pure-Python implementation using `numpy.interp` for
  in-range evaluation and manual edge-slope propagation for linear extrapolation
  beyond the grid. The public API (`__call__`, `get_x`, `get_y`, `integrate`)
  is unchanged; behaviour is identical including linear extrapolation.
  The `galapy.internal.interp` pybind11 extension is no longer compiled.
- `PhotoGXY.photoSED`: bandpass integration is now performed on each filter's
  own native wavelength grid (via `log_interp`) instead of slicing the SSP
  array; this removes resolution artefacts for narrow bands and supports
  evaluation outside the SSP wavelength range without zero-padding.
- `PMS.get_fluxes`: accepts an optional `interp` callable; when provided, each
  band integral is computed over the filter's native grid rather than the SSP
  grid.
- SSP libraries ending in `.refined` are no longer required for accurate
  photometric fitting; `parsec22.NTL` now gives the same photometric accuracy
  as `parsec22.NTL.refined` in the same wall time.
- `galapy.Galaxy.GXY`: the galaxy emission is now computed eagerly — once at
  construction and again at the end of every `set_parameters` — and cached in
  `self._Ltot`. `get_emission` is now a thin accessor that returns the cached
  luminosity (recomputing only if `**kwargs` update the parameters), so a `GXY`
  object is always in a fully self-consistent, queryable state. The average
  linear attenuation `Aavg` (in `[0, 1]`) is now always stored after each
  update; the `store_attenuation` argument of `get_emission` is deprecated and
  ignored.
- `galapy.analysis.plot.corner_derived`: new `labels` keyword argument — a
  `{key: latex_label}` mapping that overrides the axis label of the listed
  quantities. This is the way to give a custom quantity added via
  `Results.add_property` a proper LaTeX symbol instead of its escaped name (it
  also overrides the built-in label of any default quantity). Labels are raw
  LaTeX without the surrounding `$`; the `log10` wrapping is still applied on
  top for log-scaled keys. Purely cosmetic and per-call — nothing is persisted
  on the `Results` object.

### Added

- `galapy.internal.interp`: new pure-Python `log_interp` class — piecewise
  power-law (log-log space) interpolator with power-law extrapolation beyond
  the grid boundary and a log-space trapezoid integration rule; used internally
  by `PhotoGXY.photoSED` to evaluate the galaxy SED on each filter's native
  wavelength grid.
- `galapy.sampling.Results.Results`: selectable derived quantities. The new
  `derived` argument chooses which of the built-in per-sample quantities
  (`SED`, `Mstar`, `Mdust`, `Mgas`, `Zstar`, `Zgas`, `SFR`, `TMC`, `TDD`) to
  compute and store; `None` stores all and `SED` is always stored regardless.
  Non-finite samples are sentinelled to `-inf` via a physical-validity gate and
  excluded by the statistics helpers. New `add_property(func, name=None)` method
  computes and stores one or more custom quantities after the run (`func` is
  `f(model)` or a `{name: callable}` mapping); the set of stored quantities is
  tracked in `_derived` and serialised in `dump`/`load`.
- `galapy-fit`: new `store_quantities` parameter-file option selecting which
  built-in derived quantities are computed and written to the results file
  (a subset shrinks the output and speeds up post-processing; `SED` is always
  stored). Wired end-to-end through `_expand_hyperpar` → job → the serial and
  parallel samplers → `store_results` → `dump_results(derived=)`;
  `getattr`-guarded so older parameter files without the key keep working.
  Documented in the `galapy-genparams` template.
- `doc/notebooks/custom_derived_quantities.ipynb`: new how-to notebook showing
  how to compute and store custom derived quantities from a `Results` object
  with `add_property`, query them with the statistics helpers, plot them with
  `corner_derived`, and persist them, including the same-shape-per-sample,
  average-in-linear-space and `-inf` sentinel caveats.

### Internal

- `tests/Test_Results.py`: new test suite covering the `Results` derived-quantity
  machinery — the built-in quantities are all computed, tracked in `_derived`,
  exposed as attributes with the expected shapes (scalar vs 2-D `SED`) and
  finite/physical values; `add_property` with a single callable (named and
  auto-named), a `{name: callable}` mapping, and an array-valued quantity, plus
  its error cases; and round-tripping the stored quantities through `dump`/`load`.

### Fixed

- `galapy.analysis.plot.corner_derived`: custom scalar derived quantities added
  via `Results.add_property` now appear in the triangle plot. The available-keys
  set is drawn from `res._derived` (filtered to one-value-per-sample quantities)
  instead of the static `_derived_quantity_meta`, so it also honours the
  `store_quantities` subset. Quantities without an entry in
  `_derived_quantity_meta` fall back to a linear axis and an upright label
  (their name, with underscores escaped); array-valued quantities such as the
  `SED` are excluded.

## [0.6.0] - 2026-06-12

### Added
- `galapy.analysis.plot.corner_derived` function for plotting the marginal 2d posterior
  of derived parameters. The API is completely equivalent to the one
  used for the free parameters
- `galapy.sampling.Run`: `PipelineState` class encapsulates all per-object
  fitting state (`data`, `model`, `noise`, `handler`), replacing the module-level
  `global_dict`. Multiple independent fits can now coexist in the same Python
  process without shared mutable global state.
- `galapy.sampling.Run`: `_expand_hyperpar()` decomposes a single parameter
  file into a flat list of NxK single-job specifications, where N is the number
  of sources (inferred from the shape of `fluxes`) and K is the number of model
  variants (`models` list).
- `galapy.sampling.Run`: `_model_suffixes()` generates descriptive output-file
  suffixes encoding only the topology keys that vary across model variants (e.g.
  `AGNFalse`, `SFHinsitu_AGNTrue`).
- `galapy-fit`: catalogue fitting by passing a 2-D `fluxes` array (shape NxM)
  to fit N sources in sequence, one source fitted parallely at a time.
  The MPI path for true multi-node parallelism is reserved for a future release.
- `galapy-fit`: multi-model runs by adding a `models` list to the parameter file
  to test K model configurations on every source, launching NxK jobs in total.
  Intended for Bayesian model comparison via the nested-sampling log-evidence.
- `galapy-genparams`: `--catalogue` / `-cat` flag generates a multi-source
  parameter file template with 2-D array inputs, a `models` list, and examples
  for both AGN toggling and multi-SFH comparison (showing the correct pattern
  of keeping topology-shared parameters in the base `galaxy_parameters` and
  SFH-specific parameters inside each variant).
- Per-source fixed parameter overrides: a plain list of N values in
  `galaxy_parameters` (e.g. `'redshift': [z0, z1, ..., zN-1]`) pins that
  parameter independently for each source. Shape mismatches and single-source
  lists raise `ValueError` at load time.
- `galapy.sampling.Sampler`: new `log_evidence()` method returning
  `(logz, logzerr)` for nested samplers (`dynesty`: from
  `results.logz[-1]` / `results.logzerr[-1]`; `nautilus`: from
  `sampler.log_z`, error is `None`). Returns `(None, None)` for emcee.
- `galapy.sampling.Results.Results`: stores `logz` and `logzerr`
  as instance attributes (both `None` for emcee runs). Evidence is
  persisted in the HDF5 results file (both full and lightweight modes)
  and restored on load. Backward compatible: older files without the
  field load with `logz = logzerr = None`.
- `galapy.analysis.model_comparison`: new submodule. Provides
  stateless posterior estimators operating on raw `(values, weights)`
  arrays — `weighted_quantile`, `weighted_mean`, `weighted_std`,
  `credible_interval` — generalising the class methods of
  `GalaxyResults`. Also provides `bayes_factor(logz1, logz2)` and
  `jeffreys_scale(log_bf)` as entry points for Bayesian model
  comparison; full multi-model comparison tooling reserved for a future
  release.

### Changed
- `galapy.sampling.Run`: `loglikelihood(par, state, **kwargs)` and
  `logprob(par, state, **kwargs)` now take an explicit `PipelineState`
  argument instead of reading from module-level global state, making
  concurrent calls for different objects safe.
- `galapy.sampling.Run`: `initialize()` returns a `PipelineState` instance (previously
  returned the module-level `global_dict`).
- `galapy-fit`: internal dispatch always routes through `_expand_hyperpar()`;
  single-source / single-model parameter files are fully backward compatible.

### Internal
- `galapy.sampling.Run._sample_catalogue`: preserved as scaffolding for the
  forthcoming MPI entry point (`mpi4py.futures.MPIPoolExecutor`); no longer
  called by `galapy-fit` in the single-node path.
  CPU-binding (`os.sched_setaffinity`) and two-level dispatch infrastructure in
  `_catalogue_worker` are retained for reuse when MPI is wired in

### Fixed
- `galapy.sampling.Run.loglikelihood`: wrapped model evaluation and likelihood
  computation in `numpy.errstate(all='ignore')` to suppress spurious
  `RuntimeWarning` messages (invalid value, divide by zero, overflow,
  underflow) that arise for parameter combinations outside the physically
  valid range. The result is checked with `numpy.isfinite` and mapped to
  `-numpy.inf` if non-finite, so the sampler always receives a valid sentinel.
  The existing `except RuntimeError` guard for C++ model errors is preserved.
- `galapy.sampling.Results.GalaxyResults.__init__`: applied the same
  `numpy.errstate(all='ignore')` guard to the posterior SED recomputation
  loop, preventing identical warnings at store time. Added a `numpy.isfinite`
  check on the computed SED: if the SED is entirely non-finite, all derived
  scalar quantities (`Mstar`, `Mdust`, `Mgas`, `Zstar`, `Zgas`, `SFR`,
  `TMC`, `TDD`) are set to `-inf` to avoid silently storing values computed
  from a broken model state.
- `MANIFEST.in` now includes the *.tpp extensions used for templated headers of the
  C++ library sector
- support for more out-of-the-box architectures is now made available (WSL compliant
  and intel-based MacOS architectures

## [0.5.7] - 2026-06-11

### Added
- `galapy.sampling.Sampler`: nautilus (Neural Network-Boosted Nested Sampler)
  is now a supported backend. Adds entries to
  `_library_default_sampler_kw` (`n_live=1500`, `n_networks=4`) and
  `_library_default_sampling_kw` (`f_live=0.01`, `n_eff=8000`,
  `discard_exploration=True`, `verbose=True`), and `elif` dispatch blocks in
  `__init__`, `run_sampling`, `return_samples_logl_weights`, and
  `save_results`. The prior is passed via `prior_kwargs` (not `prior_args`) so
  that nautilus calls `prior_transform(u, prior_limits=…)` rather than
  `prior_transform(prior_limits, u)`.
- `galapy-fit`: `sampler = 'nautilus'` is now a valid choice in the parameter
  file. Adds the corresponding `elif` block in `sample()`, a galapy-level
  default entry in `_default_sampling_kw`, and documentation links in the
  parameter file template.

### Changed
- `galapy.sampling.Sampler`: renamed `_default_sampler_kw` ->
  `_library_default_sampler_kw` and `_default_sampling_kw` ->
  `_library_default_sampling_kw` to make explicit that these hold raw library
  baselines, distinct from the galapy-level overrides in `Run.py`.
- `nautilus-sampler` added as an explicit dependency in `pyproject.toml`,
    `setup.py`, and `requirements.txt`. Also:
  - `INSTALL.rst`: added nautilus-sampler to the dependency table.
  - `README.rst`: added `nautilus-sampler` to the dependencies summary.
  - `doc/guides/parameter_file.rst`: documented `sampler = 'nautilus'` as a
    valid choice; added description of the Neural Network-Boosted Nested Sampling
    algorithm and the `nautilus_default_sampler_kw` / `nautilus_default_sampling_kw`
    reference blocks under items 3 and 4.

### Fixed
- `MANIFEST.in`: added `recursive-include` directives for `pybind11/*.h` and
  `c++/**/*.{h,cpp}` so that C++ header files are included in the source
  distribution. Previously, building from the sdist (e.g. on a Python version
  with no pre-compiled wheel available) failed with
  `fatal error: pyb11_serialize.h: No such file or directory`.

### Build
- Bumped `cibuildwheel` from v2.16.5 to v2.22.0 in the wheel-build workflow.
  v2.16.5 predates Python 3.13 and 3.14; v2.22.0 adds support for both,
  extending the published wheel matrix to cover all CPython versions from
  3.7 through 3.14.

## [0.5.6] - 2026-06-08

### Changed
- `galapy.sampling.Sampler`: the `__init__` and `run_sampling` methods now
  accept a single `sampler_kw` / `sampling_kw` dict instead of separate
  `dynesty_sampler_kw` / `emcee_sampler_kw` (and their `run_sampling`
  counterparts). The four flat module-level default dicts have been
  consolidated into two nested dicts (`_default_sampler_kw`,
  `_default_sampling_kw`) keyed by sampler name, making it straightforward
  to register a new sampler without adding module-level names.
- All `if/if` dispatch chains in `Sampler` and `Run.sample()` converted to
  `if/elif/else`; unknown sampler names now raise an explicit error at
  construction time rather than silently falling through.
- Parameter file template (`galapy-genparams`): `sampler_kw` and
  `sampling_kw` comments now include links to the upstream library API
  reference (emcee, dynesty) and note that keys must match the chosen
  sampler.

### Added
- `galapy-download-database` gains two new flags:
  - `--update` / `-u`: compares the version recorded in the installed
    database's `version` file against the target release (latest by default)
    and re-downloads only when they differ. Prints an informative message
    when the database is already up to date.
  - `--force` / `-f`: unconditionally re-downloads and overwrites whatever
    is already present on disk.

### Fixed
- `download_file()` no longer silently swallows `HTTPError`: the exception
  is now re-raised after printing, preventing an empty file from being
  written to disk when a requested resource (e.g. a filter band) does not
  exist at the remote URL. As a result, requesting a filter band absent from
  the database now fails immediately with the correct message
  *"Filter … provided is not present in galapy database."* instead of
  leaving a zero-byte file that would poison subsequent lookups.

## [0.5.5] - 2026-06-03

### Added
- Comprehensive test suite for `galapy.internal` subpackage:
  `Test_Internal_Constants.py` (physical constants and unit-conversion
  functions), `Test_Internal_Utils.py` (utility functions: numerical
  integration, interpolation helpers, string/dict utilities, statistics),
  and `Test_Internal_Interp.py` (pybind11 `lin_interp` — construction,
  interpolation accuracy, extrapolation, integration, input variants).
- Test suite for `galapy.SFH_core` pybind11 binding (`Test_SFH_core.py`):
  covers all five SFH models (`insitu`, `constant`, `delayedexp`,
  `lognormal`, `interpolated`), pinned reference values for SFR and
  stellar/dust/gas mass, quenching behaviour, and pickle round-trip.
  Designed to be implementation-agnostic so it will validate a future
  pure-Python reimplementation of the same interface.

### Fixed
- `galapy-download-database` (and `download_database()`) now reads
  `GITHUB_TOKEN` from the environment and passes it as an
  `Authorization` header to the GitHub Releases API. Eliminates
  the 403 rate-limit errors that caused macOS CI jobs to fail when
  multiple matrix runs hit the API simultaneously.

### CI
- GitHub Actions `tests.yml`: cache `~/.galapy/galapy_database` with
  `actions/cache@v4` so the database is downloaded only on cold-cache
  runs; expose `GITHUB_TOKEN` to the install step for authenticated
  API access.
- Both workflow files opt into Node.js 24 via
  `FORCE_JAVASCRIPT_ACTIONS_TO_NODE24: true`, resolving the
  Node.js 20 deprecation warning ahead of the September 2026
  forced cutover.

## [0.5.4] - 2026-05-19

### Fixed
- Renamed AGN Fritz+2006 template parameters from `agn.ct`, `agn.al`, `agn.be`,
  `agn.ta`, `agn.rm`, `agn.ia` to `agn.template.ct` etc. — the old keys were
  silently ignored during fitting due to a clash in the nested-dict parsing of
  `ModelParameters`.

### Added
- `tests/Test_Run.py`: end-to-end test suite for the fitting pipeline covering
  `Run.initialize`, `Run.loglikelihood`, `Run.logprob`, all four SFH model
  variants, AGN/Radio/X-ray components, noise model, upper limits, custom
  filters, and the prior-transform utility.

### Changed
- Default sampler changed from `emcee` to `dynesty`.

---

## [0.5.3] - 2024-04-20

### Fixed
- Bug in `get_parameters_summary_statistics` when called with
  `stat_type='bestfit_and_interval'`.

### Added
- Installation instructions for Windows users.
- Extended installation guide in documentation.
- arXiv badge in README.
- Docstrings for the bandpass-transmission pybind11 interface.

### Changed
- Minimum required version of matplotlib raised to 3.6.

---

## [0.5.2] - 2024-02-19

### Fixed
- Missing import in sampling module.

### Added
- Tutorial: derivation of the attenuation curve in the results-analysis notebook.
- Docstrings for bandpass transmission (pybind11 interface).

### Changed
- Default dynesty sampler keywords and sampling keywords revised.
- `PMS` class inputs generalised to accept any iterable (not only numpy arrays); added documentation.

---

## [0.5.1] - 2024-02-15

### Fixed
- Bug in `Results` loading (`method='hdf5'`, `lightweight=False`) for runs that
  did not include a noise model.

### Added
- Tutorial for fitting with an interpolated SFH.
- Docstrings for `Cosmology`, `InterGalacticMedium`, `XRayBinaries`, and
  `Synchrotron` modules.

### Changed
- Photometric fluxes are now computed in the observer's frame.
- CI: GitHub Actions runners updated from v3 to v4.

---

## [0.5.0] - 2024-02-13

### Added
- Complete quick-start documentation and extended API reference.
- macOS classifier in package metadata.
- numpy declared as an explicit build dependency.

### Changed
- Project renamed to `galapy-fit` on PyPI.
- `bumpver` integrated for automated version management.

---

## [0.4.0] - 2024-02-09

### Added
- `LICENSE` file (GPLv3).
- Documentation pages for `CSP`, `GXY`, `ISM`, `NFF`, and `SFH` modules.
- Catalogue-loading tutorial.
- `import galapy` now imports the full public API.

### Changed
- New integration scheme for stellar mass in the CSP module: integration variable
  changed from ψ(t) dt to dM(t), implemented in C++. This changes the internal
  approximation for passive galaxies.

### Fixed
- Bug in interpolated SFH (now compliant with `GXY` interface).
- Rare crash (`'Warning in subtract'`) caused by negative times in the time
  tuple at very early ages.
- Multiprocessing on macOS Apple Silicon (Darwin).
- Bug in `_recursive_list_ssp_libs` introduced by the new SSP-library
  auto-detection.

---

## [0.3.0] - 2023-12-07

> **Note:** released as `v0.3.0-lw`;

### Added
- New treatment for upper limits with credible-interval support.
- Lightweight/heavyweight HDF5 storage modes, integrated in the entry points.
- New module `galapy.io` (depends on `h5py`).
- Abstract base class `GalaPyObject` in `galapy.internal.abc`.
- `ModelParameters.return_nested()` can now be called with no arguments to
  return all internally stored parameters (free + fixed).

### Fixed
- PAH template extrapolation: added `erf` damping to suppress discontinuities.

---

## [0.2.0] - 2023-10-12

> **Note:** released as `v0.2.0-lw`.

### Added
- Interpolated (empirical) SFH support.
- `galapy-genparams` entry point: `--SFH_model` flag to select the SFH model
  when generating the parameter file.
- Functions for reading TOPCAT-format and CSV catalogue files (`cat_to_dict`).
- New helper utilities (`shorten_string`, filter-name listing).

### Fixed
- Bug in stellar-mass integration (linear -> logarithmic binning; different
  approximation for passive galaxies).
- Bug in interpolated SFH age integration.
- Long-standing spelling errors propagated across the package.
- Various minor plotting and array-casting fixes.

---

## [0.1.0] - 2023-05-15

> **Note:** released as `v0.1.0-lw`.
> Marks the transition to **pybind11** C++ bindings (replacing the previous
> CPython extension strategy) and the migration to the new internal database
> format. Users upgrading from `v0.0.3-lw` must re-download the database.

### Added
- Complete renewal of `galapy.sampling.Run`: now supports parallel runs via
  `multiprocessing` and both `emcee` and `dynesty` samplers.
- Upper-limit support in SED-plotting functions.
- AGN safety check: `fAGN >= 1.0` is now rejected at parameter-setting time.
- PAH suppression for wavelengths beyond `lambda_Wien`.

### Fixed
- Bug in `set_parameters`: now raises an exception when the requested age
  exceeds the age of the universe at the given redshift.
- Bug in SED plotting when redshift is a free parameter.
- Age initialisation conflicting with the selected redshift in the run script.

---

## [0.0.3] - 2023-02-25

> **Note:** released as `v0.0.3-lw`.
> Last release using the CPython C-extension strategy; `v0.1.0-lw` supersedes
> it with pybind11 bindings.

### Added
- Inter-Galactic Medium (IGM) module implementing the Inoue et al. (2014) model.
- Noise modelling (`galapy.Noise`): `CalibrationError` class.
- Abstract interfaces in `galapy.internal.abc`; `Model` base class required for
  all physical models.
- `galapy.Handlers` module (renamed from `GalaxyParameters`); new unified
  `ModelParameters` handler for galaxy + noise.
- Docstrings for the `Galaxy` module; physical-units documentation page.
- `pytest` added to requirements.

### Fixed
- Bug in `Handlers.GXYParameters`.
- Bug in `ibstree_interface` integrate function.
- Likelihood function: NaN from the noise term now returns `-inf` instead of
  propagating.
- Bug in parameter-setting when changing redshift with IGM disabled.

---

## [0.0.2] - 2023-01-18

> **Note:** released as `v0.0.2-lw`.
> Near-complete implementation checkpoint; the noise modelling term was still
> pending and was completed in `v0.0.3-lw`.

### Added
- `Test_GxyPar` test module.
- `cat_to_dict` function for reading TOPCAT-like and CSV files.

### Fixed
- Bug in `galapy-fit` entry point: SFH model was not correctly selected for
  models other than the default.
- Bug in `get_avgAtt()`.
- Various minor array-casting and import fixes.

---

## [0.0.1] - 2022-08-29

> **Note:** released as `v0.0.1-lw` — initial pre-release.

- First public release of the GalaPy spectral modelling library.
