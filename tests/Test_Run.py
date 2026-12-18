#------------------------------------------------------------------------------#
#                  Test of galapy.sampling.Run module.                         #
#------------------------------------------------------------------------------#
"""
Tests for the galapy fitting pipeline (Run module).

Covers:
- Run.initialize / PipelineState.initialize: builds PipelineState with model,
  observation, handler, noise
- Free vs. fixed parameter registration
- AGN template parameter keys (agn.template.*)
- AGN model selection (agn_model: Fritz2006 / Panchromatic)
- SFH model variants
- Run.loglikelihood and Run.logprob behaviour
- Upper-limit handling
- Noise (calibration error) model integration
- Prior transform utility
- Catalogue-mode: _catalogue_worker builds independent PipelineState per object
"""

import numpy as np
import pytest

from types import SimpleNamespace

from galapy.sampling import Run
from galapy.sampling.Run import PipelineState, _expand_hyperpar, _model_suffixes
from galapy.sampling.Run import _unique_suffixes
from galapy.Galaxy import PhotoGXY
from galapy.sampling.Observation import Observation
from galapy.sampling.Statistics import transform_to_prior_unit_cube
from galapy.Handlers import ModelParameters

# ---------------------------------------------------------------------------
# Shared test data
# ---------------------------------------------------------------------------

BANDS  = ['GOODS.b', 'GOODS.v', 'GOODS.i', 'GOODS.z']
FLUXES = np.array([1.0e-4, 3.0e-4, 9.0e-4, 2.0e-3])
ERRORS = FLUXES * 0.1
UPLIMS = np.zeros(len(BANDS), dtype=bool)

BASE_PARAMS = {
    'age'            : ([6., 11.], True),
    'redshift'       : 1.0,
    'sfh.psi_max'    : ([0.,  4.], True),
    'sfh.tau_star'   : ([6., 11.], True),
    'sfh.tau_quench' : 2e20,
    'ism.f_MC'       : 0.5,
    'ism.norm_MC'    : 100.,
    'ism.N_MC'       : ([0.,  5.], True),
    'ism.R_MC'       : ([0.,  5.], True),
    'ism.tau_esc'    : ([4.,  8.], True),
    'ism.dMClow'     : 1.3,
    'ism.dMCupp'     : 1.6,
    'ism.norm_DD'    : 1.0,
    'ism.Rdust'      : ([0.,  5.], True),
    'ism.f_PAH'      : 0.2,
    'ism.dDDlow'     : 0.7,
    'ism.dDDupp'     : 2.0,
}

AGN_PARAMS = {
    'agn.fAGN'        : ([-3., 0.], True),
    'agn.template.ct' : 40,
    'agn.template.al' : 0.,
    'agn.template.be' : -0.5,
    'agn.template.ta' : 6.,
    'agn.template.rm' : 60,
    'agn.template.ia' : 0.001,
}

PANCHROMATIC_PARAMS = {
    'agn.Lbol'       : ([6.5, 14.5], True),
    'agn.theta_view' : 0.0,
    'agn.delta'      : -0.36,
    'agn.TH'         : 1500.,
    'agn.Delta'      : 0.7,
    'agn.EBV'        : 0.02,
    'agn.RL'         : 1.e4,
}

NOISE_PARAMS = {'f_cal': ([-10., 1.], True)}


def _init(**kwargs):
    """Call Run.initialize with shared defaults; return the PipelineState."""
    params = dict(BASE_PARAMS)
    params.update(kwargs.pop('extra_params', {}))
    return Run.initialize(
        BANDS, FLUXES, ERRORS, UPLIMS,
        BANDS, params,
        **kwargs
    )


def _random_par(state):
    """Draw a random parameter vector uniformly from the prior."""
    return state.handler.rng.uniform(*state.handler.par_prior.T)


# ===========================================================================
# Initialization
# ===========================================================================

class TestInitialize:

    def test_returns_pipeline_state(self):
        state = _init()
        assert isinstance(state, PipelineState)

    def test_state_has_required_attrs(self):
        state = _init()
        for attr in ('data', 'model', 'noise', 'handler'):
            assert hasattr(state, attr)

    def test_model_is_photogxy(self):
        state = _init()
        assert isinstance(state.model, PhotoGXY)

    def test_observation_stores_fluxes(self):
        state = _init()
        assert isinstance(state.data, Observation)
        np.testing.assert_allclose(np.sort(state.data.fluxes), np.sort(FLUXES))

    def test_observation_stores_errors(self):
        state = _init()
        np.testing.assert_allclose(np.sort(state.data.errors), np.sort(ERRORS))

    def test_observation_stores_uplims(self):
        state = _init()
        assert not np.any(state.data.uplims)

    def test_noise_is_none_by_default(self):
        state = _init()
        assert state.noise is None

    def test_handler_is_model_parameters(self):
        state = _init()
        assert isinstance(state.handler, ModelParameters)

    def test_with_noise_model(self):
        state = _init(noise_model='calibration_error', noise_params=NOISE_PARAMS)
        assert state.noise is not None

    def test_with_agn(self):
        state = _init(do_AGN=True, agn_model='Fritz2006', extra_params=AGN_PARAMS)
        assert 'AGN' in state.model.components
        assert state.model.agn.model == 'Fritz2006'

    def test_initialize_agn_default_is_panchromatic(self):
        state = _init(do_AGN=True, extra_params=PANCHROMATIC_PARAMS)
        assert 'AGN' in state.model.components
        assert state.model.agn.model == 'Panchromatic'
        free = list(state.handler.par_free)
        assert 'galaxy.agn.Lbol' in free

    def test_initialize_agn_model_explicit_panchromatic(self):
        state = _init(do_AGN=True, agn_model='Panchromatic',
                      extra_params=PANCHROMATIC_PARAMS)
        assert state.model.agn.model == 'Panchromatic'

    def test_with_radio(self):
        state = _init(do_Radio=True)
        assert 'nebular' in state.model.components

    def test_with_xray(self):
        state = _init(do_Xray=True)
        assert 'XRB' in state.model.components

    def test_invalid_noise_model_warns(self):
        with pytest.warns(UserWarning, match='not valid'):
            state = _init(noise_model='nonexistent_model', noise_params={})
        assert state.noise is None

    def test_custom_filter(self):
        wl    = np.linspace(3000, 10000, 100)
        trans = np.exp(-0.5 * ((wl - 5000) / 500) ** 2)
        params = dict(BASE_PARAMS)
        params['redshift'] = 0.5
        state = Run.initialize(
            ['my_band'], np.array([5e-4]), np.array([5e-5]), np.array([False]),
            [], params,
            filter_kwargs={'my_band': {'wavelengths': wl, 'photons': trans}},
        )
        assert state.data is not None

    def test_independent_states_do_not_share_model(self):
        state1 = _init()
        state2 = _init()
        assert state1.model is not state2.model
        assert state1.handler is not state2.handler


# ===========================================================================
# Parameter registration
# ===========================================================================

class TestParameterRegistration:

    def test_free_params_are_identified(self):
        state = _init()
        free = list(state.handler.par_free)
        assert 'galaxy.age' in free
        assert 'galaxy.sfh.psi_max' in free

    def test_fixed_param_not_in_free(self):
        state = _init()
        free = list(state.handler.par_free)
        assert 'galaxy.redshift' not in free

    def test_prior_shape_matches_free_count(self):
        state = _init()
        assert state.handler.par_prior.shape == (len(state.handler.par_free), 2)

    def test_agn_template_keys_accepted_without_warning(self):
        import warnings
        with warnings.catch_warnings(record=True) as record:
            warnings.simplefilter('always')
            _init(do_AGN=True, agn_model='Fritz2006', extra_params=AGN_PARAMS)
        agn_template_warnings = [
            w for w in record
            if 'agn.template' in str(w.message)
        ]
        assert len(agn_template_warnings) == 0

    def test_agn_fAGN_is_free(self):
        state = _init(do_AGN=True, agn_model='Fritz2006', extra_params=AGN_PARAMS)
        free = list(state.handler.par_free)
        assert 'galaxy.agn.fAGN' in free

    def test_fritz_fAGN_prior_below_one(self, monkeypatch, tmp_path):
        # fAGN is a fraction (Fritz2006 rejects fAGN >= 1): the log10 prior of
        # the defaults and of the generated parameter file must stay <= 0
        import ast, re, sys
        from galapy.Galaxy import gxy_params_defaults
        assert gxy_params_defaults['agn.fAGN'][1][1] <= 0.
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(sys, 'argv', ['galapy-genparams', '--name', 'params',
                                          '-agn', 'Fritz2006'])
        Run._generate_parameter_file()
        text = (tmp_path / 'params.py').read_text()
        entry = re.search(r"^\s*'agn\.fAGN'\s*:\s*(\(.*\)),\s*$", text, re.M)
        prior, log = ast.literal_eval(entry.group(1))
        assert log is True and prior[1] <= 0.

    def test_generated_panchromatic_fixed_parameters(self, monkeypatch, tmp_path):
        # the generated parameter file fixes the hot-dust temperature and the
        # torus opening angle to the defaults of the model, and frees the rest
        import ast, sys
        from galapy.AGN_core.Panchromatic import agn_build_params
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(sys, 'argv', ['galapy-genparams', '--name', 'params',
                                          '-agn', 'Panchromatic'])
        Run._generate_parameter_file()
        tree = ast.parse((tmp_path / 'params.py').read_text())
        pars = next(ast.literal_eval(node.value) for node in tree.body
                    if isinstance(node, ast.Assign)
                    and node.targets[0].id == 'galaxy_parameters')
        agn = {k[4:]: v for k, v in pars.items() if k.startswith('agn.')}
        default = agn_build_params()
        assert set(agn) == set(default)
        fixed = {k: v for k, v in agn.items() if not isinstance(v, tuple)}
        assert fixed == {k: default[k] for k in ('TH', 'Delta')}

    def test_panchromatic_free_param_registered(self):
        state = _init(do_AGN=True, agn_model='Panchromatic',
                      extra_params=PANCHROMATIC_PARAMS)
        free = list(state.handler.par_free)
        assert 'galaxy.agn.Lbol' in free

    def test_agn_old_keys_trigger_warning(self):
        old_key_params = dict(BASE_PARAMS)
        old_key_params.update({'agn.fAGN': ([-3., 0.], True), 'agn.ct': 40})
        with pytest.warns(UserWarning, match='galaxy.agn.ct'):
            Run.initialize(
                BANDS, FLUXES, ERRORS, UPLIMS,
                BANDS, old_key_params,
                do_AGN=True, agn_model='Fritz2006',
            )

    def test_noise_free_param_registered(self):
        state = _init(noise_model='calibration_error', noise_params=NOISE_PARAMS)
        free = list(state.handler.par_free)
        assert 'noise.f_cal' in free


# ===========================================================================
# SFH model variants
# ===========================================================================

@pytest.mark.parametrize('sfh_model,extra', [
    ('insitu', {}),
    ('delayedexp', {
        'sfh.psi_norm' : ([0., 4.], True),
        'sfh.k_shape'  : 1.0,
        'sfh.Mdust'    : 1e8,
        'sfh.Zgxy'     : 0.02,
    }),
    ('lognormal', {
        'sfh.psi_norm'   : ([0., 4.], True),
        'sfh.sigma_star' : 1.0,
        'sfh.Mdust'      : 1e8,
        'sfh.Zgxy'       : 0.02,
    }),
    ('constant', {
        'sfh.psi'   : ([0., 4.], True),
        'sfh.Mdust' : 1e8,
        'sfh.Zgxy'  : 0.02,
    }),
])
def test_sfh_model_initializes_and_evaluates(sfh_model, extra):
    params = dict(BASE_PARAMS)
    if sfh_model != 'insitu':
        params.pop('sfh.psi_max', None)
        params.pop('sfh.tau_star', None)
    params.update(extra)
    state = Run.initialize(BANDS, FLUXES, ERRORS, UPLIMS, BANDS, params,
                           sfh_model=sfh_model)
    par = state.handler.par_prior.mean(axis=1)
    ll  = Run.loglikelihood(par, state)
    assert isinstance(float(ll), float)


# ===========================================================================
# Loglikelihood
# ===========================================================================

class TestLoglikelihood:

    def setup_method(self):
        self.state = _init()

    def test_returns_float(self):
        ll = Run.loglikelihood(_random_par(self.state), self.state)
        assert isinstance(float(ll), float)

    def test_finite_or_neginf(self):
        ll = Run.loglikelihood(_random_par(self.state), self.state)
        assert np.isfinite(ll) or ll == -np.inf

    def test_finite_at_prior_midpoint(self):
        par = self.state.handler.par_prior.mean(axis=1)
        assert np.isfinite(Run.loglikelihood(par, self.state))

    def test_all_uplims(self):
        uplims_all = np.ones(len(BANDS), dtype=bool)
        state = Run.initialize(BANDS, FLUXES, ERRORS, uplims_all, BANDS, BASE_PARAMS)
        ll = Run.loglikelihood(state.handler.par_prior.mean(axis=1), state)
        assert isinstance(float(ll), float)

    def test_mixed_uplims(self):
        uplims_mixed = np.array([False, True, False, True])
        state = Run.initialize(BANDS, FLUXES, ERRORS, uplims_mixed, BANDS, BASE_PARAMS)
        ll = Run.loglikelihood(state.handler.par_prior.mean(axis=1), state)
        assert isinstance(float(ll), float)

    @pytest.mark.parametrize('method', ['simple', 'chi2', 'S12'])
    def test_uplim_methods(self, method):
        uplims_mixed = np.array([False, True, False, False])
        state = Run.initialize(BANDS, FLUXES, ERRORS, uplims_mixed, BANDS, BASE_PARAMS)
        par = state.handler.par_prior.mean(axis=1)
        ll  = Run.loglikelihood(par, state, method_uplims=method)
        assert isinstance(float(ll), float)

    def test_with_noise_model(self):
        state = _init(noise_model='calibration_error', noise_params=NOISE_PARAMS)
        par = state.handler.par_prior.mean(axis=1)
        assert np.isfinite(Run.loglikelihood(par, state))

    def test_agn_model(self):
        state = _init(do_AGN=True, agn_model='Fritz2006', extra_params=AGN_PARAMS)
        par   = state.handler.par_prior.mean(axis=1)
        ll    = Run.loglikelihood(par, state)
        assert isinstance(float(ll), float)

    def test_panchromatic_agn_model(self):
        state = _init(do_AGN=True, agn_model='Panchromatic',
                      extra_params=PANCHROMATIC_PARAMS)
        par   = state.handler.par_prior.mean(axis=1)
        ll    = Run.loglikelihood(par, state)
        assert isinstance(float(ll), float)

    def test_agn_kwargs_reach_the_model(self):
        state = _init(do_AGN=True, agn_model='Panchromatic',
                      agn_kwargs={'fsc': 0.03, 'N0': None},
                      extra_params=PANCHROMATIC_PARAMS)
        core = state.model.agn.core
        assert core.fsc == 0.03
        assert core.N0 is None


# ===========================================================================
# Logprob (prior-bounded loglikelihood)
# ===========================================================================

class TestLogprob:

    def setup_method(self):
        self.state = _init()

    def test_finite_or_neginf_inside_prior(self):
        lp = Run.logprob(_random_par(self.state), self.state)
        assert np.isfinite(lp) or lp == -np.inf

    def test_above_prior_is_neginf(self):
        par_out = self.state.handler.par_prior[:, 1] + 1.0
        assert Run.logprob(par_out, self.state) == -np.inf

    def test_below_prior_is_neginf(self):
        par_out = self.state.handler.par_prior[:, 0] - 1.0
        assert Run.logprob(par_out, self.state) == -np.inf

    def test_midpoint_equals_loglikelihood(self):
        par = self.state.handler.par_prior.mean(axis=1)
        assert Run.logprob(par, self.state) == pytest.approx(
            Run.loglikelihood(par, self.state)
        )


# ===========================================================================
# Prior transform utility
# ===========================================================================

class TestPriorTransform:

    def test_zero_maps_to_lower_bound(self):
        prior  = np.array([[2., 5.], [0., 1.]])
        result = transform_to_prior_unit_cube(np.zeros(2), prior)
        np.testing.assert_allclose(result, prior[:, 0])

    def test_one_maps_to_upper_bound(self):
        prior  = np.array([[2., 5.], [0., 1.]])
        result = transform_to_prior_unit_cube(np.ones(2), prior)
        np.testing.assert_allclose(result, prior[:, 1])

    def test_half_maps_to_midpoint(self):
        prior  = np.array([[0., 10.], [4., 8.]])
        result = transform_to_prior_unit_cube(np.full(2, 0.5), prior)
        np.testing.assert_allclose(result, prior.mean(axis=1))

    def test_output_within_prior_range(self):
        prior   = np.array([[1., 4.], [-2., 3.]])
        samples = np.random.default_rng(0).random((100, 2))
        for s in samples:
            r = transform_to_prior_unit_cube(s, prior)
            assert np.all(r >= prior[:, 0])
            assert np.all(r <= prior[:, 1])


# ===========================================================================
# Catalogue worker
# ===========================================================================

class TestCatalogueWorker:

    def _make_shared_kw(self):
        return dict(
            galaxy_parameters = BASE_PARAMS,
            sfh_model         = 'insitu',
            ssp_lib           = 'parsec22.NT',
            do_Radio          = False,
            do_Xray           = False,
            do_AGN            = False,
            agn_model         = 'Panchromatic',
            noise_model       = None,
            noise_parameters  = {},
            noise_kwargs      = {},
            lstep             = None,
            filters_custom    = None,
            method_uplims     = 'chi2',
            sampler           = 'dynesty',
            nwalkers          = None,
            nsamples          = None,
            sampler_kw        = {},
            sampling_kw       = {},
            output_directory  = '/tmp',
            store_method      = 'hdf5',
            store_lightweight = True,
            pickle_sampler    = False,
            pickle_raw        = False,
        )

    def test_worker_builds_independent_states(self):
        # Verify that two catalogue entries produce independent PipelineState
        # objects (no shared model references).
        obj1 = dict(bands=BANDS, fluxes=FLUXES,      errors=ERRORS,      uplims=UPLIMS)
        obj2 = dict(bands=BANDS, fluxes=FLUXES * 2., errors=ERRORS * 2., uplims=UPLIMS)

        state1 = PipelineState.initialize(
            obj1['bands'], obj1['fluxes'], obj1['errors'], obj1['uplims'],
            obj1['bands'], BASE_PARAMS,
        )
        state2 = PipelineState.initialize(
            obj2['bands'], obj2['fluxes'], obj2['errors'], obj2['uplims'],
            obj2['bands'], BASE_PARAMS,
        )

        assert state1.model is not state2.model
        np.testing.assert_allclose(state1.data.fluxes, FLUXES)
        np.testing.assert_allclose(state2.data.fluxes, FLUXES * 2.)

    def test_worker_uplims_default_to_false(self):
        obj = dict(bands=BANDS, fluxes=FLUXES, errors=ERRORS)  # no uplims key
        state = PipelineState.initialize(
            obj['bands'], obj['fluxes'], obj['errors'],
            obj.get('uplims') if obj.get('uplims') is not None
                else np.zeros_like(np.asarray(obj['bands']), dtype=bool),
            obj.get('filters', obj['bands']),
            BASE_PARAMS,
        )
        assert not np.any(state.data.uplims)


# ===========================================================================
# Model suffix generation
# ===========================================================================

class TestModelSuffixes:

    def test_single_varying_key(self):
        variants = [
            dict(sfh_model='insitu', do_AGN=False, do_Radio=False, do_Xray=False),
            dict(sfh_model='insitu', do_AGN=True,  do_Radio=False, do_Xray=False),
        ]
        sfx = _model_suffixes(variants)
        assert sfx == ['AGNFalse', 'AGNTrue']

    def test_two_varying_keys(self):
        variants = [
            dict(sfh_model='insitu',     do_AGN=False, do_Radio=False, do_Xray=False),
            dict(sfh_model='insitu',     do_AGN=True,  do_Radio=False, do_Xray=False),
            dict(sfh_model='delayedexp', do_AGN=False, do_Radio=False, do_Xray=False),
            dict(sfh_model='delayedexp', do_AGN=True,  do_Radio=False, do_Xray=False),
        ]
        sfx = _model_suffixes(variants)
        assert sfx == [
            'SFHinsitu_AGNFalse', 'SFHinsitu_AGNTrue',
            'SFHdelayedexp_AGNFalse', 'SFHdelayedexp_AGNTrue',
        ]

    def test_agn_model_varying(self):
        variants = [
            dict(sfh_model='insitu', do_AGN=True, agn_model='Fritz2006',
                 do_Radio=False, do_Xray=False),
            dict(sfh_model='insitu', do_AGN=True, agn_model='Panchromatic',
                 do_Radio=False, do_Xray=False),
        ]
        sfx = _model_suffixes(variants)
        assert sfx == ['AGNFritz2006', 'AGNPanchromatic']

    def test_agn_model_none_is_skipped(self):
        # agn_model is resolved to None for variants without an AGN: it must
        # not appear in that variant's suffix, and suffixes must stay unique.
        variants = [
            dict(sfh_model='insitu', do_AGN=False, agn_model=None,
                 do_Radio=False, do_Xray=False),
            dict(sfh_model='insitu', do_AGN=True,  agn_model='Fritz2006',
                 do_Radio=False, do_Xray=False),
            dict(sfh_model='insitu', do_AGN=True,  agn_model='Panchromatic',
                 do_Radio=False, do_Xray=False),
        ]
        sfx = _model_suffixes(variants)
        assert sfx == ['AGNFalse', 'AGNTrue_AGNFritz2006',
                       'AGNTrue_AGNPanchromatic']

    def test_no_varying_keys_returns_empty_strings(self):
        variants = [
            dict(sfh_model='insitu', do_AGN=False, do_Radio=False, do_Xray=False),
        ]
        sfx = _model_suffixes(variants)
        assert sfx == ['']


# ===========================================================================
# _expand_hyperpar
# ===========================================================================

def _make_hyperpar(**overrides):
    """Build a minimal single-source SimpleNamespace mimicking a parameter file."""
    ns = SimpleNamespace(
        bands             = BANDS,
        fluxes            = FLUXES,
        errors            = ERRORS,
        uplims            = UPLIMS,
        filters           = BANDS,
        filters_custom    = None,
        galaxy_parameters = dict(BASE_PARAMS),
        sfh_model         = 'insitu',
        ssp_lib           = 'parsec22.NT',
        do_AGN            = False,
        agn_model         = 'Panchromatic',
        do_Radio          = False,
        do_Xray           = False,
        noise_model       = None,
        noise_parameters  = {},
        noise_kwargs      = {},
        lstep             = None,
        method_uplims     = 'chi2',
        sampler           = 'dynesty',
        nwalkers          = None,
        nsamples          = None,
        sampler_kw        = {},
        sampling_kw       = {},
        output_directory  = '/tmp',
        run_id            = '',
        store_method      = 'hdf5',
        store_lightweight = False,
        pickle_sampler    = False,
        pickle_raw        = False,
    )
    for k, v in overrides.items():
        setattr(ns, k, v)
    return ns


class TestExpandHyperpar:

    # ---- basic shape detection ----

    def test_single_source_single_model(self):
        jobs = _expand_hyperpar(_make_hyperpar())
        assert len(jobs) == 1

    def test_multi_source_no_models(self):
        fluxes = np.stack([FLUXES, FLUXES * 2, FLUXES * 3])
        errors = np.stack([ERRORS, ERRORS * 2, ERRORS * 3])
        uplims = np.zeros((3, len(BANDS)), dtype=bool)
        jobs = _expand_hyperpar(_make_hyperpar(
            fluxes=fluxes, errors=errors, uplims=uplims
        ))
        assert len(jobs) == 3

    def test_single_source_multi_model(self):
        models = [dict(do_AGN=False), dict(do_AGN=True)]
        jobs = _expand_hyperpar(_make_hyperpar(models=models))
        assert len(jobs) == 2

    def test_multi_source_multi_model_cross_product(self):
        N = 3
        fluxes = np.stack([FLUXES] * N)
        errors = np.stack([ERRORS] * N)
        uplims = np.zeros((N, len(BANDS)), dtype=bool)
        models = [dict(do_AGN=False), dict(do_AGN=True)]
        jobs = _expand_hyperpar(_make_hyperpar(
            fluxes=fluxes, errors=errors, uplims=uplims, models=models
        ))
        assert len(jobs) == N * 2

    # ---- per-source fluxes in each job ----

    def test_each_job_gets_correct_source_fluxes(self):
        fluxes = np.stack([FLUXES, FLUXES * 2])
        errors = np.stack([ERRORS, ERRORS * 2])
        uplims = np.zeros((2, len(BANDS)), dtype=bool)
        jobs = _expand_hyperpar(_make_hyperpar(
            fluxes=fluxes, errors=errors, uplims=uplims
        ))
        np.testing.assert_allclose(jobs[0].fluxes, FLUXES)
        np.testing.assert_allclose(jobs[1].fluxes, FLUXES * 2)

    # ---- per-source galaxy_parameters ----

    def test_per_source_param_is_split_correctly(self):
        N = 2
        redshifts = [0.5, 1.0]
        gp = dict(BASE_PARAMS)
        gp['redshift'] = redshifts
        fluxes = np.stack([FLUXES] * N)
        errors = np.stack([ERRORS] * N)
        uplims = np.zeros((N, len(BANDS)), dtype=bool)
        jobs = _expand_hyperpar(_make_hyperpar(
            fluxes=fluxes, errors=errors, uplims=uplims,
            galaxy_parameters=gp,
        ))
        assert jobs[0].galaxy_parameters['redshift'] == pytest.approx(0.5)
        assert jobs[1].galaxy_parameters['redshift'] == pytest.approx(1.0)

    def test_per_source_param_with_single_source_raises(self):
        gp = dict(BASE_PARAMS)
        gp['redshift'] = [0.5, 1.0]
        with pytest.raises(ValueError, match='only 1 source'):
            _expand_hyperpar(_make_hyperpar(galaxy_parameters=gp))

    def test_per_source_param_wrong_length_raises(self):
        N = 3
        gp = dict(BASE_PARAMS)
        gp['redshift'] = [0.5, 1.0]   # length 2, not 3
        fluxes = np.stack([FLUXES] * N)
        errors = np.stack([ERRORS] * N)
        uplims = np.zeros((N, len(BANDS)), dtype=bool)
        with pytest.raises(ValueError, match='2 entries but 3 sources'):
            _expand_hyperpar(_make_hyperpar(
                fluxes=fluxes, errors=errors, uplims=uplims,
                galaxy_parameters=gp,
            ))

    # ---- run_id generation ----

    def test_run_id_single_source_empty(self):
        jobs = _expand_hyperpar(_make_hyperpar(run_id=''))
        assert jobs[0].run_id == ''

    def test_run_id_single_source_named(self):
        jobs = _expand_hyperpar(_make_hyperpar(run_id='ngc2403'))
        assert jobs[0].run_id == 'ngc2403'

    def test_run_id_multi_source_auto(self):
        N = 3
        fluxes = np.stack([FLUXES] * N)
        errors = np.stack([ERRORS] * N)
        uplims = np.zeros((N, len(BANDS)), dtype=bool)
        jobs = _expand_hyperpar(_make_hyperpar(
            fluxes=fluxes, errors=errors, uplims=uplims, run_id=''
        ))
        assert [j.run_id for j in jobs] == ['obj0', 'obj1', 'obj2']

    def test_run_id_multi_source_list(self):
        N = 2
        fluxes = np.stack([FLUXES] * N)
        errors = np.stack([ERRORS] * N)
        uplims = np.zeros((N, len(BANDS)), dtype=bool)
        jobs = _expand_hyperpar(_make_hyperpar(
            fluxes=fluxes, errors=errors, uplims=uplims,
            run_id=['src_a', 'src_b'],
        ))
        assert [j.run_id for j in jobs] == ['src_a', 'src_b']

    def test_run_id_with_model_suffix(self):
        models = [dict(do_AGN=False), dict(do_AGN=True)]
        jobs = _expand_hyperpar(_make_hyperpar(run_id='ngc2403', models=models))
        assert jobs[0].run_id == 'ngc2403_AGNFalse'
        assert jobs[1].run_id == 'ngc2403_AGNTrue'

    # ---- model config propagation ----

    def test_model_override_do_agn(self):
        models = [dict(do_AGN=False), dict(do_AGN=True)]
        jobs = _expand_hyperpar(_make_hyperpar(models=models))
        assert jobs[0].do_AGN is False
        assert jobs[1].do_AGN is True

    def test_model_override_sfh_model(self):
        models = [dict(sfh_model='insitu'), dict(sfh_model='delayedexp')]
        jobs = _expand_hyperpar(_make_hyperpar(models=models))
        assert jobs[0].sfh_model == 'insitu'
        assert jobs[1].sfh_model == 'delayedexp'

    def test_agn_model_top_level_propagates(self):
        jobs = _expand_hyperpar(_make_hyperpar(do_AGN=True, agn_model='Fritz2006'))
        assert jobs[0].agn_model == 'Fritz2006'

    def test_agn_kwargs_top_level_and_override(self):
        models = [dict(do_AGN=True), dict(do_AGN=True, agn_kwargs={'N0': None})]
        jobs = _expand_hyperpar(_make_hyperpar(agn_kwargs={'fsc': 0.03}, models=models))
        assert jobs[0].agn_kwargs == {'fsc': 0.03}
        assert jobs[1].agn_kwargs == {'N0': None}
        assert jobs[0].run_id != jobs[1].run_id

    def test_missing_agn_kwargs_defaults_to_empty(self):
        hp = _make_hyperpar(do_AGN=True)
        # kept for backward compatibility (version<=v0.6.3): a parameter
        # file without agn_kwargs
        assert not hasattr(hp, 'agn_kwargs')
        assert _expand_hyperpar(hp)[0].agn_kwargs == {}

    def test_model_override_agn_model(self):
        models = [dict(do_AGN=True, agn_model='Fritz2006'),
                  dict(do_AGN=True, agn_model='Panchromatic')]
        jobs = _expand_hyperpar(_make_hyperpar(run_id='ngc2403', models=models))
        assert jobs[0].agn_model == 'Fritz2006'
        assert jobs[1].agn_model == 'Panchromatic'
        assert jobs[0].run_id == 'ngc2403_AGNFritz2006'
        assert jobs[1].run_id == 'ngc2403_AGNPanchromatic'

    def test_missing_agn_model_defaults_to_panchromatic_and_warns(self):
        hp = _make_hyperpar(do_AGN=True)
        # kept for backward compatibility (version<=v0.6.3): a parameter
        # file without agn_model
        del hp.agn_model
        with pytest.warns(FutureWarning, match='agn_model'):
            jobs = _expand_hyperpar(hp)
        assert jobs[0].agn_model == 'Panchromatic'

    def test_missing_agn_model_no_warning_without_agn(self):
        import warnings
        hp = _make_hyperpar(do_AGN=False)
        del hp.agn_model
        with warnings.catch_warnings(record=True) as record:
            warnings.simplefilter('always')
            jobs = _expand_hyperpar(hp)
        assert not [w for w in record if issubclass(w.category, FutureWarning)]
        assert jobs[0].agn_model == 'Panchromatic'

    def test_missing_agn_model_no_warning_if_variant_sets_it(self):
        import warnings
        hp = _make_hyperpar(models=[dict(do_AGN=True, agn_model='Fritz2006')])
        del hp.agn_model
        with warnings.catch_warnings(record=True) as record:
            warnings.simplefilter('always')
            jobs = _expand_hyperpar(hp)
        assert not [w for w in record if issubclass(w.category, FutureWarning)]
        assert jobs[0].agn_model == 'Fritz2006'

    def test_model_galaxy_parameters_patch(self):
        extra_gp = {'sfh.psi_max': ([0., 3.], True)}
        models = [dict(galaxy_parameters=extra_gp)]
        jobs = _expand_hyperpar(_make_hyperpar(models=models))
        assert 'sfh.psi_max' in jobs[0].galaxy_parameters

    # ---- uplims default to False ----

    def test_uplims_none_defaults_to_all_false(self):
        jobs = _expand_hyperpar(_make_hyperpar(uplims=None))
        assert not np.any(jobs[0].uplims)

    # ---- run_id list wrong length raises ----

    def test_run_id_list_wrong_length_raises(self):
        N = 3
        fluxes = np.stack([FLUXES] * N)
        errors = np.stack([ERRORS] * N)
        uplims = np.zeros((N, len(BANDS)), dtype=bool)
        with pytest.raises(ValueError, match='run_id has 2 entries but 3 sources'):
            _expand_hyperpar(_make_hyperpar(
                fluxes=fluxes, errors=errors, uplims=uplims,
                run_id=['a', 'b'],
            ))


# ===========================================================================
# Unique output names for model variants
# ===========================================================================

class TestUniqueRunIds:
    """Every variant must get its own run_id, also when the variants differ
    only in settings that the suffixes do not encode: otherwise their results
    files would overwrite each other."""

    @staticmethod
    def _ids(**overrides):
        jobs = _expand_hyperpar(_make_hyperpar(**overrides))
        ids = [j.run_id for j in jobs]
        assert len(set(ids)) == len(ids)
        return ids

    def test_noise_model_is_encoded(self):
        models = [dict(noise_model=None), dict(noise_model='calibration_error')]
        assert self._ids(run_id='g', models=models) == [
            'g_NoiseNone', 'g_Noisecalibration_error']

    def test_shared_noise_model_overridden_by_none(self):
        # the shared block has a noise model, one variant switches it off
        models = [dict(), dict(noise_model=None)]
        assert self._ids(run_id='g', noise_model='calibration_error',
                         models=models) == [
            'g_Noisecalibration_error', 'g_NoiseNone']

    def test_ssp_lib_is_encoded(self):
        models = [dict(ssp_lib='parsec22.NT'), dict(ssp_lib='bc03.basel.chab')]
        assert self._ids(run_id='g', models=models) == [
            'g_SSPparsec22.NT', 'g_SSPbc03.basel.chab']

    def test_galaxy_parameters_only_get_the_index(self):
        models = [dict(galaxy_parameters={'ism.f_MC': 0.3}),
                  dict(galaxy_parameters={'ism.f_MC': 0.7})]
        assert self._ids(run_id='g', models=models) == ['g_m0', 'g_m1']

    def test_index_goes_on_every_variant(self):
        # variants 0 and 1 collide, variant 2 does not: all get the index
        models = [dict(sfh_model='insitu', noise_parameters={'f_cal': 0.01}),
                  dict(sfh_model='insitu', noise_parameters={'f_cal': 0.10}),
                  dict(sfh_model='delayedexp')]
        assert self._ids(run_id='g', models=models) == [
            'g_SFHinsitu_m0', 'g_SFHinsitu_m1', 'g_SFHdelayedexp_m2']

    def test_catalogue_with_colliding_variants(self):
        N = 2
        models = [dict(noise_parameters={'f_cal': 0.01}),
                  dict(noise_parameters={'f_cal': 0.10})]
        ids = self._ids(fluxes=np.stack([FLUXES] * N),
                        errors=np.stack([ERRORS] * N),
                        uplims=np.zeros((N, len(BANDS)), dtype=bool),
                        models=models)
        assert sorted(ids) == ['obj0_m0', 'obj0_m1', 'obj1_m0', 'obj1_m1']

    def test_single_source_empty_run_id(self):
        # an empty run_id would fall back to the date and time, the same for
        # variants finishing in the same minute
        models = [dict(noise_parameters={'f_cal': 0.01}),
                  dict(noise_parameters={'f_cal': 0.10})]
        ids = self._ids(run_id='', models=models)
        assert all(ids)

    def test_existing_suffixes_unchanged(self):
        models = [dict(do_AGN=False), dict(do_AGN=True)]
        assert self._ids(run_id='g', models=models) == ['g_AGNFalse', 'g_AGNTrue']

    def test_no_index_when_already_unique(self):
        models = [dict(sfh_model='insitu', noise_model=None),
                  dict(sfh_model='delayedexp', noise_model=None)]
        assert self._ids(run_id='g', models=models) == [
            'g_SFHinsitu', 'g_SFHdelayedexp']

    def test_unique_suffixes_helper(self):
        assert _unique_suffixes(['a', 'b']) == ['a', 'b']
        assert _unique_suffixes(['a', 'a', 'b']) == ['a_m0', 'a_m1', 'b_m2']
        assert _unique_suffixes(['', '']) == ['m0', 'm1']


# ===========================================================================
# The cosmo hyper-parameter reaches the model
# ===========================================================================

def _cosmo_dict(name):
    """A custom-cosmology dictionary, tabulated from a pre-computed one."""
    from galapy.Cosmology import CSM
    csm = CSM(name)
    return {'redshift': np.asarray(csm.DL.get_x()),
            'luminosity_distance': np.asarray(csm.DL.get_y()),
            'age': np.asarray(csm.age.get_y())}


def _dl(name, z=1.0):
    from galapy.Cosmology import CSM
    return float(CSM(name).DL(z))


@pytest.fixture
def captured_states(monkeypatch):
    """Replace the samplers with a stub recording the state they receive."""
    seen = []
    def _fake(state, **kwargs):
        seen.append(state)
    monkeypatch.setattr(Run, '_sample_serial', _fake)
    monkeypatch.setattr(Run, '_sample_parallel', _fake)
    return seen


class TestCosmology:

    def test_reference_cosmologies_differ(self):
        # otherwise the tests below would not tell them apart
        assert _dl('WMAP9') != pytest.approx(_dl('Planck18'), rel=1e-3)

    def test_jobs_carry_cosmo(self):
        jobs = _expand_hyperpar(_make_hyperpar(cosmo='WMAP9'))
        assert jobs[0].cosmo == 'WMAP9'

    def test_default_without_the_key(self):
        hp = _make_hyperpar()
        assert not hasattr(hp, 'cosmo')
        assert _expand_hyperpar(hp)[0].cosmo == 'Planck18'

    def test_same_cosmology_for_every_variant(self):
        # a 'cosmo' key in a models entry is ignored: one cosmology per file
        models = [dict(do_AGN=False), dict(do_AGN=True, cosmo='Planck15')]
        jobs = _expand_hyperpar(_make_hyperpar(cosmo='WMAP9', models=models))
        assert [j.cosmo for j in jobs] == ['WMAP9', 'WMAP9']

    @pytest.mark.parametrize('cosmo', [42, None, {'redshift': [0., 1.]}])
    def test_invalid_raises_before_any_job(self, cosmo):
        with pytest.raises(ValueError, match='not a valid cosmology'):
            _expand_hyperpar(_make_hyperpar(cosmo=cosmo))

    @pytest.mark.parametrize('cosmo', ['WMAP9', 'dict'])
    def test_catalogue_worker_builds_the_model_with_it(self, captured_states, cosmo):
        value = _cosmo_dict('WMAP9') if cosmo == 'dict' else cosmo
        N = 2
        jobs = _expand_hyperpar(_make_hyperpar(
            fluxes=np.stack([FLUXES] * N), errors=np.stack([ERRORS] * N),
            uplims=np.zeros((N, len(BANDS)), dtype=bool), cosmo=value))
        for job in jobs:
            Run._catalogue_worker(job)
        assert len(captured_states) == N
        for state in captured_states:
            assert float(state.model.cosmo.DL(1.0)) == pytest.approx(_dl('WMAP9'), rel=1e-12)
            # the model dump (stored in the results files) carries it too
            dumped = state.model.dump()['cosmo']
            assert np.allclose(dumped['luminosity_distance'],
                               _cosmo_dict('WMAP9')['luminosity_distance'])

    @pytest.mark.parametrize('serial', [True, False])
    def test_run_builds_the_model_with_it(self, captured_states, monkeypatch,
                                          tmp_path, serial):
        import sys
        pfile = tmp_path / 'params.py'
        pfile.write_text(f'''
import numpy
bands  = {BANDS!r}
fluxes = numpy.array( {FLUXES.tolist()!r} )
errors = 0.1 * fluxes
uplims = None
filters = bands
filters_custom = None
method_uplims = 'chi2'
cosmo = 'WMAP9'
sfh_model = 'insitu'
ssp_lib = 'parsec22.NT'
do_AGN = False
do_Radio = False
do_Xray = False
lstep = None
noise_model = None
noise_kwargs = {{}}
noise_parameters = {{}}
galaxy_parameters = {BASE_PARAMS!r}
sampler = 'dynesty'
nwalkers = None
nsamples = None
sampler_kw = {{}}
sampling_kw = {{}}
loglikelihood = None
output_directory = {str(tmp_path)!r}
run_id = 'g'
store_method = 'hdf5'
store_lightweight = False
pickle_sampler = False
pickle_raw = False
''')
        argv = ['galapy-fit', str(pfile)] + (['--serial'] if serial else [])
        monkeypatch.setattr(sys, 'argv', argv)
        Run._run()
        assert len(captured_states) == 1
        assert float(captured_states[0].model.cosmo.DL(1.0)) == pytest.approx(
            _dl('WMAP9'), rel=1e-12)
