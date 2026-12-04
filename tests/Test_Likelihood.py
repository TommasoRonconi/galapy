#------------------------------------------------------------------------------#
#           Test of the built-in log-likelihood and its normalisation          #
#------------------------------------------------------------------------------#
"""
Tests for the built-in log-likelihood (``Statistics.gaussian_loglikelihood``
and ``Run.loglikelihood``), normalised since v0.6.3.

Covers:
- the value against an independent reference built on ``scipy.stats.norm``
  (``logpdf`` for detections and 'chi2' limits, ``logcdf`` for 'S12',
  an indicator for 'simple'), for the three ``method_uplims``, with and
  without a noise model
- the relations with the v0.6.2 formula: without noise the value shifts by
  the constant K = 1/2 sum ln(2 pi sigma^2); with noise it is unchanged for
  'chi2' and 'S12'
- 'simple' with a noise model no longer depends on the errors of the limits
- f_cal -> 0 gives the likelihood without a noise model
- a noise model with all parameters fixed (no KeyError in Run.loglikelihood
  nor in Results.get_residuals / get_chi2)
- the 'S12' term stays finite far in the tail
- upper-limit flags: integers 0/1 are cast to booleans, other values raise
- invalid ``method_uplims`` raise ValueError (Statistics, Run, and
  _expand_hyperpar before any job is built)
"""

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.special import erf
from scipy.stats import norm

from galapy.sampling import Run
from galapy.sampling import Statistics
from galapy.sampling.Observation import Observation, canonical_uplims
from galapy.sampling.Results import Results
from galapy.PhotometricSystem import PMS

# ---------------------------------------------------------------------------
# Shared test data (mirrors tests/Test_Run.py)
# ---------------------------------------------------------------------------

BANDS  = ['GOODS.b', 'GOODS.v', 'GOODS.i', 'GOODS.z']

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

METHODS = [ 'simple', 'chi2', 'S12' ]

# The last band is an upper limit
UPLIMS = np.array( [ False, False, False, True ] )


def reference_loglikelihood ( data, error, model, uplims, method ) :
    """Independent reference: normalised densities from scipy.stats."""
    det = ~uplims
    val = norm.logpdf( data[det], loc = model[det], scale = error[det] ).sum()
    d, e, m = data[uplims], error[uplims], model[uplims]
    if method == 'chi2' :
        val += norm.logpdf( d, loc = m, scale = e ).sum()
    elif method == 'S12' :
        val += norm.logcdf( d, loc = m, scale = e ).sum()
    elif method == 'simple' :
        val += 0. if np.all( m <= d ) else -np.inf
    return val


def v062_loglikelihood ( data, error, model, uplims, method, noise ) :
    """The formula of galapy <= 0.6.2 (Statistics + Run), for comparison."""
    det = ~uplims
    c2 = np.sum( ( ( data[det] - model[det] ) / error[det] )**2 )
    d, e, m = data[uplims], error[uplims], model[uplims]
    if method == 'chi2' :
        u2 = np.sum( ( ( d - m ) / e )**2 )
    elif method == 'S12' :
        u2 = -2 * np.sum( np.log( np.sqrt( 0.5 * np.pi ) * e *
                                  ( 1 + erf( np.sqrt( 0.5 ) * ( d - m ) / e ) ) ) )
    elif method == 'simple' :
        # v0.6.2 returned u2 = -inf for a violated limit, and the final
        # isfinite check turned the resulting +inf into -inf
        if np.any( m > d ) :
            return -np.inf
        u2 = 0.
    llike = -0.5 * ( c2 + u2 )
    if noise :
        llike -= 0.5 * np.log( 2 * np.pi * error**2 ).sum()
    return llike


# ---------------------------------------------------------------------------
# States built around the model fluxes at the centre of the prior, so that
# every method gives a finite value: detections scattered around the model,
# the limit at twice the model flux.
# ---------------------------------------------------------------------------

@pytest.fixture( scope = 'module' )
def model_point () :
    state = Run.initialize( BANDS, np.ones( 4 ), np.ones( 4 ), UPLIMS,
                            BANDS, dict( BASE_PARAMS ) )
    par = state.handler.par_prior.mean( axis = 1 )
    state.model.set_parameters( **state.handler.return_nested( par )['galaxy'] )
    flux = np.asarray( state.model.photoSED() )
    assert np.all( np.isfinite( flux ) ) and np.all( flux > 0 )
    data = flux * np.array( [ 1.1, 0.95, 1.05, 2.0 ] )
    errors = 0.1 * data
    return SimpleNamespace( par = par, names = list( state.handler.par_free ),
                            flux = flux, data = data, errors = errors )


def _state ( mp, errors = None, uplims = UPLIMS, **kw ) :
    return Run.initialize( BANDS, mp.data,
                           mp.errors if errors is None else errors,
                           uplims, BANDS, dict( BASE_PARAMS ), **kw )


def _noise_state ( mp, f_cal = ( [-10., 1.], True ), **kw ) :
    return _state( mp, noise_model = 'calibration_error',
                   noise_params = { 'f_cal' : f_cal }, **kw )


def _with_log_fcal ( state, mp, log_fcal ) :
    """Free parameters of a noise state: the galaxy ones of ``mp`` plus f_cal."""
    free = list( state.handler.par_free )
    assert sorted( free ) == sorted( mp.names + [ 'noise.f_cal' ] )
    out = np.full( len( free ), np.nan )
    for k, v in zip( mp.names, mp.par ) :
        out[ free.index( k ) ] = v
    out[ free.index( 'noise.f_cal' ) ] = log_fcal
    return out


# ===========================================================================
# Statistics.gaussian_loglikelihood
# ===========================================================================

class TestGaussianLoglikelihood :

    data   = np.array( [ 1.0, 2.0, 3.0, 0.5, 0.8 ] )
    error  = np.array( [ 0.1, 0.3, 0.2, 0.05, 0.4 ] )
    model  = np.array( [ 1.1, 1.8, 3.3, 0.4, 0.3 ] )
    uplims = np.array( [ False, False, False, True, True ] )

    @pytest.mark.parametrize( 'method', METHODS )
    def test_matches_scipy_reference ( self, method ) :
        got = Statistics.gaussian_loglikelihood( self.data, self.error,
                                                 self.model, self.uplims,
                                                 method_uplims = method )
        ref = reference_loglikelihood( self.data, self.error, self.model,
                                       self.uplims, method )
        assert np.isfinite( got )
        assert got == pytest.approx( ref, rel = 1e-12 )

    @pytest.mark.parametrize( 'method', METHODS )
    def test_no_limits_is_sum_of_gaussian_densities ( self, method ) :
        uplims = np.zeros( 5, dtype = bool )
        got = Statistics.gaussian_loglikelihood( self.data, self.error,
                                                 self.model, uplims,
                                                 method_uplims = method )
        ref = norm.logpdf( self.data, loc = self.model, scale = self.error ).sum()
        assert got == pytest.approx( ref, rel = 1e-12 )

    def test_default_method_is_simple ( self ) :
        assert ( Statistics.gaussian_loglikelihood( self.data, self.error,
                                                    self.model, self.uplims )
                 == Statistics.gaussian_loglikelihood(
                     self.data, self.error, self.model, self.uplims,
                     method_uplims = 'simple' ) )

    def test_simple_rejects_model_above_the_limit ( self ) :
        model = self.model.copy()
        model[3] = 0.6   # limit is 0.5
        assert Statistics.gaussian_loglikelihood(
            self.data, self.error, model, self.uplims,
            method_uplims = 'simple' ) == -np.inf

    def test_simple_ignores_the_errors_of_the_limits ( self ) :
        values = []
        for e_lim in ( 0., 1e-3, 10. ) :
            error = self.error.copy()
            error[ self.uplims ] = e_lim
            values.append( Statistics.gaussian_loglikelihood(
                self.data, error, self.model, self.uplims,
                method_uplims = 'simple' ) )
        assert np.all( np.isfinite( values ) )
        assert values[0] == values[1] == values[2]

    def test_S12_is_finite_far_in_the_tail ( self ) :
        # z = (d - m) / sigma = -12: the v0.6.2 expression gave -inf
        data, error, model = np.array( [ 0. ] ), np.array( [ 1. ] ), np.array( [ 12. ] )
        got = Statistics.gaussian_loglikelihood( data, error, model,
                                                 np.array( [ True ] ),
                                                 method_uplims = 'S12' )
        assert np.isfinite( got )
        assert got == pytest.approx( norm.logcdf( -12. ), rel = 1e-10 )
        with np.errstate( divide = 'ignore' ) :
            assert v062_loglikelihood( data, error, model, np.array( [ True ] ),
                                       'S12', noise = False ) == -np.inf

    @pytest.mark.parametrize( 'method', METHODS )
    def test_nan_model_is_rejected ( self, method ) :
        for k in ( 0, 3 ) :   # a detection and a limit
            model = self.model.copy()
            model[k] = np.nan
            assert Statistics.gaussian_loglikelihood(
                self.data, self.error, model, self.uplims,
                method_uplims = method ) == -np.inf

    def test_zero_error_on_a_detection_is_rejected ( self ) :
        error = self.error.copy()
        error[0] = 0.
        assert Statistics.gaussian_loglikelihood(
            self.data, error, self.model, self.uplims,
            method_uplims = 'chi2' ) == -np.inf

    @pytest.mark.parametrize( 'method', METHODS )
    def test_integer_uplims_equal_booleans ( self, method ) :
        as_int = Statistics.gaussian_loglikelihood(
            self.data, self.error, self.model, [ 0, 0, 0, 1, 1 ],
            method_uplims = method )
        as_bool = Statistics.gaussian_loglikelihood(
            self.data, self.error, self.model, self.uplims,
            method_uplims = method )
        assert as_int == as_bool

    @pytest.mark.parametrize( 'method', [ 'bogus', None, 'CHI2' ] )
    def test_invalid_method_raises ( self, method ) :
        with pytest.raises( ValueError, match = 'method_uplims' ) :
            Statistics.gaussian_loglikelihood( self.data, self.error,
                                               self.model, self.uplims,
                                               method_uplims = method )


class TestUplimTerms :

    def test_simple_uplim ( self ) :
        d, e = np.array( [ 1., 2. ] ), np.array( [ 0.1, 0.1 ] )
        assert Statistics.simple_uplim( d, e, np.array( [ 1., 1.9 ] ) ) == 0.
        assert Statistics.simple_uplim( d, e, np.array( [ 1.1, 1.9 ] ) ) == np.inf
        assert Statistics.simple_uplim( d, e, np.array( [ np.nan, 1. ] ) ) == np.inf

    def test_chi2_uplim_is_minus_two_log_cdf ( self ) :
        d, e, m = np.array( [ 1., 2. ] ), np.array( [ 0.3, 0.5 ] ), np.array( [ 1.2, 0.4 ] )
        assert Statistics.chi2_uplim( d, e, m ) == pytest.approx(
            -2 * norm.logcdf( d, loc = m, scale = e ).sum(), rel = 1e-12 )

    def test_gaussian_deviance ( self ) :
        d, e, m = np.array( [ 1., 2. ] ), np.array( [ 0.3, 0.5 ] ), np.array( [ 1.2, 0.4 ] )
        assert Statistics.gaussian_deviance( d, e, m ) == pytest.approx(
            -2 * norm.logpdf( d, loc = m, scale = e ).sum(), rel = 1e-12 )


# ===========================================================================
# Run.loglikelihood on a real model
# ===========================================================================

class TestRunLoglikelihood :

    @pytest.mark.parametrize( 'method', METHODS )
    def test_no_noise_matches_reference ( self, model_point, method ) :
        mp = model_point
        got = Run.loglikelihood( mp.par, _state( mp ), method_uplims = method )
        ref = reference_loglikelihood( mp.data, mp.errors, mp.flux, UPLIMS,
                                       method )
        assert np.isfinite( got )
        assert got == pytest.approx( ref, rel = 1e-9 )

    @pytest.mark.parametrize( 'method', METHODS )
    def test_noise_matches_reference ( self, model_point, method ) :
        mp = model_point
        state = _noise_state( mp )
        f_cal = 0.2
        got = Run.loglikelihood( _with_log_fcal( state, mp, np.log10( f_cal ) ),
                                 state, method_uplims = method )
        err = np.sqrt( mp.errors**2 + ( f_cal * mp.flux )**2 )
        ref = reference_loglikelihood( mp.data, err, mp.flux, UPLIMS, method )
        assert np.isfinite( got )
        assert got == pytest.approx( ref, rel = 1e-9 )

    @pytest.mark.parametrize( 'method', METHODS )
    def test_vanishing_fcal_equals_no_noise ( self, model_point, method ) :
        mp = model_point
        state = _noise_state( mp )
        with_noise = Run.loglikelihood( _with_log_fcal( state, mp, -10. ),
                                        state, method_uplims = method )
        without = Run.loglikelihood( mp.par, _state( mp ), method_uplims = method )
        assert with_noise == pytest.approx( without, rel = 1e-9 )

    @pytest.mark.parametrize( 'method', METHODS )
    def test_shift_from_v062_without_noise_is_K ( self, model_point, method ) :
        mp = model_point
        got = Run.loglikelihood( mp.par, _state( mp ), method_uplims = method )
        old = v062_loglikelihood( mp.data, mp.errors, mp.flux, UPLIMS, method,
                                  noise = False )
        norm_set = ~UPLIMS if method == 'simple' else slice( None )
        K = 0.5 * np.log( 2 * np.pi * mp.errors[norm_set]**2 ).sum()
        assert got - old == pytest.approx( -K, rel = 1e-9 )

    @pytest.mark.parametrize( 'method', [ 'chi2', 'S12' ] )
    def test_noise_unchanged_from_v062 ( self, model_point, method ) :
        mp = model_point
        state = _noise_state( mp )
        f_cal = 0.2
        got = Run.loglikelihood( _with_log_fcal( state, mp, np.log10( f_cal ) ),
                                 state, method_uplims = method )
        err = np.sqrt( mp.errors**2 + ( f_cal * mp.flux )**2 )
        old = v062_loglikelihood( mp.data, err, mp.flux, UPLIMS, method,
                                  noise = True )
        assert got == pytest.approx( old, rel = 1e-9 )

    def test_simple_with_noise_ignores_the_errors_of_the_limits ( self, model_point ) :
        # v0.6.2 added -1/2 ln(2 pi sigma'^2) of the limits too, a term that
        # depends on the parameters (and diverges for zero-error limits)
        mp = model_point
        values = []
        for e_lim in ( 0., mp.errors[3], 10 * mp.errors[3] ) :
            errors = mp.errors.copy()
            errors[3] = e_lim
            state = _noise_state( mp, errors = errors )
            values.append( Run.loglikelihood(
                _with_log_fcal( state, mp, -10. ), state,
                method_uplims = 'simple' ) )
        assert np.all( np.isfinite( values ) )
        assert values[0] == pytest.approx( values[1], rel = 1e-12 )
        assert values[0] == pytest.approx( values[2], rel = 1e-12 )

    @pytest.mark.parametrize( 'method', METHODS )
    def test_fixed_fcal ( self, model_point, method ) :
        # all the noise parameters fixed: handler.return_nested(par) has no
        # 'noise' key (KeyError up to v0.6.2)
        mp = model_point
        f_cal = 0.05
        state = _noise_state( mp, f_cal = f_cal )
        assert 'noise.f_cal' not in state.handler.par_free
        got = Run.loglikelihood( mp.par, state, method_uplims = method )
        err = np.sqrt( mp.errors**2 + ( f_cal * mp.flux )**2 )
        ref = reference_loglikelihood( mp.data, err, mp.flux, UPLIMS, method )
        assert got == pytest.approx( ref, rel = 1e-9 )

    def test_fixed_fcal_results_residuals ( self, model_point ) :
        mp = model_point
        f_cal = 0.05
        state = _noise_state( mp, f_cal = f_cal )
        nsamp = 4
        res = Results( state.model, state.handler,
                       np.tile( mp.par, ( nsamp, 1 ) ), np.zeros( nsamp ),
                       sample_weights = np.ones( nsamp ),
                       data = state.data, noise = state.noise,
                       sampler_name = 'dynesty' )
        err = np.sqrt( mp.errors**2 + ( f_cal * mp.flux )**2 )
        assert res.get_residuals( standardised = True ) == pytest.approx(
            ( mp.data - mp.flux ) / err, rel = 1e-9 )
        assert np.isfinite( res.get_chi2() )

    def test_invalid_method_raises ( self, model_point ) :
        mp = model_point
        with pytest.raises( ValueError, match = 'method_uplims' ) :
            Run.loglikelihood( mp.par, _state( mp ), method_uplims = 'bogus' )

    def test_integer_uplims_in_the_state ( self, model_point ) :
        mp = model_point
        state = _state( mp, uplims = [ 0, 0, 0, 1 ] )
        assert state.data.uplims.dtype == bool
        assert ( Run.loglikelihood( mp.par, state, method_uplims = 'chi2' )
                 == Run.loglikelihood( mp.par, _state( mp ),
                                       method_uplims = 'chi2' ) )


# ===========================================================================
# Upper-limit flags
# ===========================================================================

class TestUplimsValidation :

    @pytest.mark.parametrize( 'uplims', [
        [ False, True ], [ 0, 1 ], [ 0., 1. ], np.array( [ 0, 1 ], dtype = np.uint8 ),
        np.array( [ False, True ] ) ] )
    def test_accepted ( self, uplims ) :
        out = canonical_uplims( uplims )
        assert out.dtype == bool
        assert out.tolist() == [ False, True ]

    @pytest.mark.parametrize( 'uplims', [
        [ 0, 2 ], [ -1, 0 ], [ 0.5, 1. ], [ np.nan, 0. ], [ 'True', 'False' ],
        [ None, True ] ] )
    def test_rejected ( self, uplims ) :
        with pytest.raises( ValueError, match = 'uplims' ) :
            canonical_uplims( uplims )

    def test_observation_casts_to_bool ( self ) :
        obs = Observation( BANDS, np.ones( 4 ), np.ones( 4 ), [ 0, 0, 0, 1 ],
                           PMS( *BANDS ) )
        assert obs.uplims.dtype == bool
        assert obs.uplims.tolist() == [ False, False, False, True ]

    def test_observation_rejects_bad_flags ( self ) :
        with pytest.raises( ValueError, match = 'uplims' ) :
            Observation( BANDS, np.ones( 4 ), np.ones( 4 ), [ 0, 0, 0, 2 ],
                         PMS( *BANDS ) )


# ===========================================================================
# _expand_hyperpar
# ===========================================================================

def _make_hyperpar ( **overrides ) :
    """Minimal single-source SimpleNamespace mimicking a parameter file."""
    ns = SimpleNamespace(
        bands             = BANDS,
        fluxes            = np.ones( 4 ),
        errors            = 0.1 * np.ones( 4 ),
        uplims            = UPLIMS,
        filters           = BANDS,
        filters_custom    = None,
        galaxy_parameters = dict( BASE_PARAMS ),
        sfh_model         = 'insitu',
        ssp_lib           = 'parsec22.NT',
        do_AGN            = False,
        do_Radio          = False,
        do_Xray           = False,
        noise_model       = None,
        noise_parameters  = {},
        noise_kwargs      = {},
        lstep             = None,
        method_uplims     = 'chi2',
        loglikelihood     = None,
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
    for k, v in overrides.items() :
        setattr( ns, k, v )
    return ns


class TestExpandHyperpar :

    @pytest.mark.parametrize( 'method', METHODS )
    def test_valid_methods ( self, method ) :
        jobs = Run._expand_hyperpar( _make_hyperpar( method_uplims = method ) )
        assert jobs[0].method_uplims == method

    @pytest.mark.parametrize( 'method', [ 'bogus', None, [ 'chi2' ] ] )
    def test_invalid_method_raises ( self, method ) :
        with pytest.raises( ValueError, match = 'method_uplims' ) :
            Run._expand_hyperpar( _make_hyperpar( method_uplims = method ) )

    def test_integer_uplims_become_booleans ( self ) :
        jobs = Run._expand_hyperpar( _make_hyperpar( uplims = [ 0, 0, 0, 1 ] ) )
        assert np.asarray( jobs[0].uplims ).dtype == bool
        assert list( jobs[0].uplims ) == [ False, False, False, True ]

    def test_catalogue_integer_uplims ( self ) :
        hp = _make_hyperpar( fluxes = np.ones( ( 2, 4 ) ),
                             errors = 0.1 * np.ones( ( 2, 4 ) ),
                             uplims = [ [ 0, 0, 0, 1 ], [ 1, 0, 0, 0 ] ] )
        jobs = Run._expand_hyperpar( hp )
        assert [ list( j.uplims ) for j in jobs ] == [
            [ False, False, False, True ], [ True, False, False, False ] ]

    def test_bad_uplims_raise ( self ) :
        with pytest.raises( ValueError, match = 'uplims' ) :
            Run._expand_hyperpar( _make_hyperpar( uplims = [ 0, 0, 0, 2 ] ) )
