#------------------------------------------------------------------------------#
#        Test of the auxiliary data of an observation (aux_data, v0.6.3)       #
#------------------------------------------------------------------------------#
"""
Tests for the ``aux_data`` hyper-parameter: per-object data, beyond
photometry, for a custom log-likelihood, stored with the observation.

Covers:
- Observation: validation and canonical types of ``aux`` (numpy scalars,
  0-d arrays, numpy strings, arrays copied), rejected keys and values,
  ``dump`` writes ``'aux'`` only when present (files without it stay
  readable by galapy <= 0.6.2), no aliasing, round trips through
  ``dump``/``load``, HDF5 and ``Results``
- Run._expand_hyperpar: single-source values kept whole; catalogue values
  split per source by POSITION (pandas Series with a permuted index), the
  same entry for every model variant of a source; length/shape errors;
  string columns; per-variant ``aux_data`` rejected; warning when the
  built-in likelihood would ignore the data
- PipelineState / initialize: ``state.data.aux`` populated and read by a
  custom likelihood
- Run._probe_loglikelihood: a custom likelihood failing on a missing entry
  is reported in the calling process, naming the run
- Run._catalogue_worker and Run._run: the job's aux_data reach the state
  that is sampled
- model_comparison.bayes_factor: warns when two Results were fitted to
  different data (fluxes, aux), silent on identical data including NaN
- the parameter-file templates of galapy-genparams still format and compile
"""

import sys
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from galapy.sampling import Run
from galapy.sampling.Observation import Observation
from galapy.sampling.Results import Results
from galapy.PhotometricSystem import PMS
from galapy.analysis.model_comparison import bayes_factor

# ---------------------------------------------------------------------------
# Shared test data (mirrors tests/Test_Run.py)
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

AUX = { 'logmstar' : 10.65, 'logmstar_err' : 0.15 }


@pytest.fixture( scope = 'module' )
def pms () :
    return PMS( *BANDS )


def _obs ( pms, aux = None ) :
    return Observation( BANDS, FLUXES, ERRORS, UPLIMS, pms, aux = aux )


# ---------------------------------------------------------------------------
# Module-level likelihoods (importable, hence picklable)
# ---------------------------------------------------------------------------

def aux_loglikelihood ( par, state, **kwargs ) :
    """Built-in likelihood plus a Gaussian term read from state.data.aux."""
    llike = Run.loglikelihood( par, state, **kwargs )
    if not np.isfinite( llike ) :
        return -np.inf
    mu = state.data.aux['logmstar']
    if np.isfinite( mu ) :
        llike += -0.5 * ( ( par[0] - mu ) / state.data.aux['logmstar_err'] )**2
    return llike if np.isfinite( llike ) else -np.inf


def missing_key_loglikelihood ( par, state, **kwargs ) :
    return state.data.aux['not_provided']


# ===========================================================================
# Observation
# ===========================================================================

class TestObservationAux :

    def test_default_is_empty ( self, pms ) :
        assert _obs( pms ).aux == {}
        assert _obs( pms, aux = None ).aux == {}

    def test_canonical_types ( self, pms ) :
        obs = _obs( pms, aux = {
            'f'   : np.float64( 1.5 ),
            'i'   : np.int64( 3 ),
            'b'   : np.bool_( True ),
            's'   : np.str_( 'abc' ),
            'by'  : b'xyz',
            'z'   : np.array( 2.5 ),
            'lst' : [ 1., np.nan, 3. ],
            'nan' : np.nan,
        } )
        a = obs.aux
        assert type( a['f'] ) is float and a['f'] == 1.5
        assert type( a['i'] ) is int and a['i'] == 3
        assert type( a['b'] ) is bool and a['b'] is True
        assert type( a['s'] ) is str and a['s'] == 'abc'
        assert type( a['by'] ) is str and a['by'] == 'xyz'
        assert type( a['z'] ) is float and a['z'] == 2.5
        assert isinstance( a['lst'], np.ndarray )
        np.testing.assert_array_equal( a['lst'], [ 1., np.nan, 3. ] )
        assert np.isnan( a['nan'] )

    def test_input_array_is_copied ( self, pms ) :
        arr = np.array( [ 1., 2. ] )
        obs = _obs( pms, aux = { 'a' : arr } )
        arr[0] = 99.
        assert obs.aux['a'][0] == 1.

    @pytest.mark.parametrize( 'key, error', [
        ( '',        ValueError ),
        ( 'a/b',     ValueError ),
        ( 'a.b',     ValueError ),
        ( 'a b',     ValueError ),
        ( '1a',      ValueError ),
        ( 'a\x00b',  ValueError ),
        ( 1,         TypeError  ),
    ] )
    def test_bad_keys ( self, pms, key, error ) :
        with pytest.raises( error ) :
            _obs( pms, aux = { key : 1. } )

    @pytest.mark.parametrize( 'value, error', [
        ( None,                                    TypeError  ),
        ( { 'x' : 1. },                            TypeError  ),
        ( np.array( [ 'a', 'b' ] ),                TypeError  ),
        ( np.array( [ 1., None ], dtype = object ), TypeError ),
        ( 1 + 2j,                                  TypeError  ),
        ( 'none',                                  ValueError ),
        ( 2**63,                                   ValueError ),
    ] )
    def test_bad_values ( self, pms, value, error ) :
        with pytest.raises( error ) :
            _obs( pms, aux = { 'k' : value } )

    def test_not_a_mapping ( self, pms ) :
        with pytest.raises( TypeError, match = 'dictionary' ) :
            _obs( pms, aux = [ ( 'a', 1. ) ] )

    def test_dump_without_aux_has_no_key ( self, pms ) :
        # galapy <= 0.6.2 passes every key of the dump to __init__
        assert 'aux' not in _obs( pms ).dump()

    def test_dump_with_aux ( self, pms ) :
        d = _obs( pms, aux = AUX ).dump()
        assert d['aux'] == AUX

    def test_dump_does_not_alias ( self, pms ) :
        obs = _obs( pms, aux = { 'a' : [ 1., 2. ] } )
        d = obs.dump()
        d['aux']['a'][0] = 99.
        assert obs.aux['a'][0] == 1.

    def test_load_roundtrip ( self, pms ) :
        obs = Observation.load( _obs( pms, aux = AUX ).dump() )
        assert obs.aux == AUX
        np.testing.assert_array_equal( obs.fluxes, FLUXES )

    def test_load_without_aux ( self, pms ) :
        d = _obs( pms ).dump()
        assert Observation.load( d ).aux == {}

    def test_hdf5_roundtrip ( self, pms, tmp_path ) :
        from galapy.io.hdf5 import write_to_hdf5, load_from_hdf5
        aux = { 'f' : 1.5, 'i' : 3, 'b' : True, 's' : 'abc', 'nan' : np.nan,
                'arr' : [ 1., np.nan ], 'barr' : [ True, False ],
                'mat' : np.eye( 2 ), 'np_s' : np.str_( 'u' ),
                'zero_d' : np.array( 4. ), 'empty' : [] }
        outfile = str( tmp_path / 'obs.hdf5' )
        write_to_hdf5( outfile, metadata = {}, hard = True,
                       data = _obs( pms, aux = aux ).dump() )
        ret = Observation.load( load_from_hdf5( outfile )['data'] ).aux
        assert set( ret ) == set( aux )
        assert type( ret['f'] ) is float and ret['f'] == 1.5
        assert type( ret['i'] ) is int and ret['i'] == 3
        assert type( ret['b'] ) is bool and ret['b'] is True
        assert ret['s'] == 'abc' and ret['np_s'] == 'u'
        assert np.isnan( ret['nan'] )
        assert ret['zero_d'] == 4.
        np.testing.assert_array_equal( ret['arr'], [ 1., np.nan ] )
        np.testing.assert_array_equal( ret['barr'], [ True, False ] )
        np.testing.assert_array_equal( ret['mat'], np.eye( 2 ) )
        assert ret['empty'].size == 0

    def test_results_roundtrip ( self, tmp_path ) :
        from galapy.io.hdf5 import write_to_hdf5, load_from_hdf5
        state = Run.initialize( BANDS, FLUXES, ERRORS, UPLIMS, BANDS,
                                dict( BASE_PARAMS ), aux_data = AUX )
        par0 = state.handler.par_prior.mean( axis = 1 )
        res = Results( state.model, state.handler, np.tile( par0, ( 2, 1 ) ),
                       np.zeros( 2 ), sample_weights = np.ones( 2 ),
                       data = state.data, sampler_name = 'dynesty' )
        assert res.get_observation().aux == AUX
        # in memory
        assert Results.load( res.dump() ).get_observation().aux == AUX
        # through HDF5, as the heavy results file
        outfile = str( tmp_path / 'res.hdf5' )
        write_to_hdf5( outfile, metadata = {}, hard = True,
                       results = res.dump() )
        ret = Results.load( load_from_hdf5( outfile )['results'] )
        assert ret.get_observation().aux == AUX


# ===========================================================================
# _expand_hyperpar
# ===========================================================================

def _make_hyperpar ( **overrides ) :
    """Minimal single-source SimpleNamespace mimicking a parameter file."""
    ns = SimpleNamespace(
        bands             = BANDS,
        fluxes            = FLUXES,
        errors            = ERRORS,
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
        loglikelihood     = aux_loglikelihood,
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


def _catalogue ( N, **overrides ) :
    return _make_hyperpar(
        fluxes = np.stack( [ FLUXES ] * N ),
        errors = np.stack( [ ERRORS ] * N ),
        uplims = np.zeros( ( N, len( BANDS ) ), dtype = bool ),
        **overrides )


# Two variants differing in the SFH (not in do_AGN: on the AGN branch a
# variant with an AGN and no agn_model emits an extra FutureWarning).
TWO_MODELS = [ dict( sfh_model = 'insitu' ), dict( sfh_model = 'constant' ) ]


class TestExpandHyperparAux :

    def test_absent_gives_empty ( self ) :
        jobs = Run._expand_hyperpar( _make_hyperpar() )
        assert jobs[0].aux_data == {}

    def test_single_source_kept_whole ( self ) :
        jobs = Run._expand_hyperpar( _make_hyperpar(
            aux_data = { 'logmstar' : 10.65, 'cov' : np.eye( 2 ) } ) )
        assert len( jobs ) == 1
        assert jobs[0].aux_data['logmstar'] == 10.65
        np.testing.assert_array_equal( jobs[0].aux_data['cov'], np.eye( 2 ) )

    def test_catalogue_split_per_source_and_variant ( self ) :
        N = 3
        jobs = Run._expand_hyperpar( _catalogue(
            N, models = TWO_MODELS,
            aux_data = { 'logmstar'     : [ 9., 10., np.nan ],
                         'logmstar_err' : np.array( [ .1, .2, .3 ] ),
                         'row'          : np.arange( 6. ).reshape( 3, 2 ) } ) )
        assert len( jobs ) == 2 * N
        for idx, job in enumerate( jobs ) :
            i = idx // 2   # jobs are ordered source-major
            exp = [ 9., 10., np.nan ][ i ]
            got = job.aux_data['logmstar']
            assert type( got ) is float
            assert ( np.isnan( exp ) and np.isnan( got ) ) or got == exp
            assert job.aux_data['logmstar_err'] == [ .1, .2, .3 ][ i ]
            np.testing.assert_array_equal( job.aux_data['row'],
                                           [ 2. * i, 2. * i + 1. ] )

    def test_catalogue_with_one_source ( self ) :
        jobs = Run._expand_hyperpar( _catalogue(
            1, aux_data = { 'logmstar' : [ 9.5 ] } ) )
        assert jobs[0].aux_data == { 'logmstar' : 9.5 }

    def test_pandas_series_split_by_position ( self ) :
        pd = pytest.importorskip( 'pandas' )
        col = pd.Series( [ 10.5, 10.0, 9.5 ], index = [ 2, 1, 0 ] )
        jobs = Run._expand_hyperpar( _catalogue(
            3, aux_data = { 'logmstar' : col } ) )
        assert [ j.aux_data['logmstar'] for j in jobs ] == [ 10.5, 10.0, 9.5 ]

    def test_string_columns ( self ) :
        jobs = Run._expand_hyperpar( _catalogue(
            2, aux_data = { 'u' : np.array( [ 'a', 'b' ] ),
                            'o' : np.array( [ 'c', 'd' ], dtype = object ),
                            'y' : np.array( [ b'e', b'f' ] ) } ) )
        assert [ j.aux_data['u'] for j in jobs ] == [ 'a', 'b' ]
        assert [ j.aux_data['o'] for j in jobs ] == [ 'c', 'd' ]
        assert [ j.aux_data['y'] for j in jobs ] == [ 'e', 'f' ]
        assert all( type( j.aux_data['u'] ) is str for j in jobs )

    @pytest.mark.parametrize( 'value', [ [ 1., 2. ], [ 1., 2., 3., 4. ] ] )
    def test_wrong_length ( self, value ) :
        with pytest.raises( ValueError, match = '3 sources' ) :
            Run._expand_hyperpar( _catalogue( 3, aux_data = { 'a' : value } ) )

    def test_scalar_in_catalogue ( self ) :
        with pytest.raises( ValueError, match = 'one entry per source' ) :
            Run._expand_hyperpar( _catalogue( 3, aux_data = { 'a' : 1. } ) )

    def test_object_column_rejected ( self ) :
        with pytest.raises( TypeError, match = 'object' ) :
            Run._expand_hyperpar( _catalogue(
                2, aux_data = { 'a' : np.array( [ 1., None ], dtype = object ) } ) )

    @pytest.mark.parametrize( 'aux, error', [
        ( { 'a/b' : 1. },     ValueError ),
        ( { 1 : 1. },         TypeError  ),
        ( { 'a' : None },     TypeError  ),
        ( { 'a' : { } },      TypeError  ),
        ( [ 1., 2. ],         TypeError  ),
    ] )
    def test_invalid_single_source ( self, aux, error ) :
        with pytest.raises( error ) :
            Run._expand_hyperpar( _make_hyperpar( aux_data = aux ) )

    def test_per_variant_aux_data_raises ( self ) :
        models = [ dict( sfh_model = 'insitu' ),
                   dict( sfh_model = 'constant', aux_data = AUX ) ]
        with pytest.raises( ValueError, match = 'per-variant "aux_data"' ) :
            Run._expand_hyperpar( _make_hyperpar( aux_data = AUX,
                                                  models = models ) )

    @pytest.mark.parametrize( 'logl', [ None, Run.loglikelihood ] )
    def test_builtin_likelihood_warns ( self, logl ) :
        with pytest.warns( UserWarning, match = 'does not read it' ) :
            Run._expand_hyperpar( _make_hyperpar( loglikelihood = logl,
                                                  aux_data = AUX ) )

    def test_custom_likelihood_does_not_warn ( self ) :
        with warnings.catch_warnings() :
            warnings.simplefilter( 'error' )
            Run._expand_hyperpar( _make_hyperpar( aux_data = AUX ) )

    def test_builtin_without_aux_does_not_warn ( self ) :
        with warnings.catch_warnings() :
            warnings.simplefilter( 'error' )
            Run._expand_hyperpar( _make_hyperpar( loglikelihood = None ) )


# ===========================================================================
# PipelineState and the likelihood probe
# ===========================================================================

def _state ( aux = AUX, logl = aux_loglikelihood ) :
    return Run.initialize( BANDS, FLUXES, ERRORS, UPLIMS, BANDS,
                           dict( BASE_PARAMS ), loglikelihood = logl,
                           aux_data = aux )


class TestStateAndProbe :

    def test_state_carries_aux ( self ) :
        assert _state().data.aux == AUX

    def test_likelihood_reads_aux ( self ) :
        state = _state()
        par = state.handler.par_prior.mean( axis = 1 )
        base = Run.loglikelihood( par, state, method_uplims = 'chi2' )
        got  = aux_loglikelihood( par, state, method_uplims = 'chi2' )
        exp  = base - 0.5 * ( ( par[0] - 10.65 ) / 0.15 )**2
        assert got == pytest.approx( exp )
        # a NaN estimate switches the term off
        state_nan = _state( aux = { 'logmstar' : np.nan, 'logmstar_err' : 1. } )
        assert aux_loglikelihood( par, state_nan, method_uplims = 'chi2' ) \
            == pytest.approx( base )

    def test_probe_passes ( self ) :
        Run._probe_loglikelihood( _state(), { 'method_uplims' : 'chi2' }, 'x' )

    def test_probe_skips_builtin ( self ) :
        Run._probe_loglikelihood( _state( aux = None, logl = None ),
                                  { 'method_uplims' : 'chi2' } )

    def test_probe_reports_missing_entry ( self ) :
        state = _state( logl = missing_key_loglikelihood )
        with pytest.raises( RuntimeError,
                            match = r'KeyError.*for run "obj3"' ) as exc :
            Run._probe_loglikelihood( state, { 'method_uplims' : 'chi2' },
                                      'obj3' )
        assert isinstance( exc.value.__cause__, KeyError )


# ===========================================================================
# Plumbing: _catalogue_worker and _run hand aux_data to the sampled state
# ===========================================================================

@pytest.fixture
def captured ( monkeypatch ) :
    """Replace the samplers with a stub recording the state they receive."""
    seen = []
    def _fake ( state, **kwargs ) :
        seen.append( state )
    monkeypatch.setattr( Run, '_sample_serial',   _fake )
    monkeypatch.setattr( Run, '_sample_parallel', _fake )
    return seen


class TestPlumbing :

    def test_catalogue_worker ( self, captured ) :
        jobs = Run._expand_hyperpar( _catalogue(
            2, aux_data = { 'logmstar' : [ 9., 10. ],
                            'logmstar_err' : [ .1, .2 ] } ) )
        for job in jobs :
            Run._catalogue_worker( job )
        assert [ s.data.aux['logmstar'] for s in captured ] == [ 9., 10. ]

    def test_catalogue_worker_probes_the_likelihood ( self, captured ) :
        jobs = Run._expand_hyperpar( _catalogue(
            2, loglikelihood = missing_key_loglikelihood,
            aux_data = { 'logmstar' : [ 9., 10. ] } ) )
        with pytest.raises( RuntimeError, match = 'obj0' ) :
            Run._catalogue_worker( jobs[0] )
        assert captured == []

    @pytest.mark.parametrize( 'serial', [ True, False ] )
    def test_run ( self, captured, monkeypatch, tmp_path, serial ) :
        # the parameter file imports its likelihood from this module
        monkeypatch.syspath_prepend( str( __import__( 'pathlib' ).Path( __file__ ).parent ) )
        pfile = tmp_path / 'params.py'
        pfile.write_text( f'''
import numpy
from Test_AuxData import aux_loglikelihood
bands  = {BANDS!r}
fluxes = numpy.array( [ {FLUXES.tolist()!r}, {FLUXES.tolist()!r} ] )
errors = 0.1 * fluxes
uplims = None
filters = bands
filters_custom = None
method_uplims = 'chi2'
aux_data = {{ 'logmstar' : [ 9., 10. ], 'logmstar_err' : [ .1, .2 ] }}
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
loglikelihood = aux_loglikelihood
output_directory = {str(tmp_path)!r}
run_id = []
store_method = 'hdf5'
store_lightweight = False
pickle_sampler = False
pickle_raw = False
''' )
        argv = [ 'galapy-fit', str( pfile ) ] + ( [ '--serial' ] if serial else [] )
        monkeypatch.setattr( sys, 'argv', argv )
        Run._run()
        assert [ s.data.aux['logmstar'] for s in captured ] == [ 9., 10. ]

        # a likelihood reading a missing entry stops the run before sampling
        pfile.write_text( pfile.read_text().replace(
            'aux_loglikelihood', 'missing_key_loglikelihood' ) )
        captured.clear()
        with pytest.raises( RuntimeError, match = 'obj0' ) :
            Run._run()
        assert captured == []


# ===========================================================================
# bayes_factor: data check
# ===========================================================================

def _run_like ( logz, **obs_overrides ) :
    obs = dict( bands = '|'.join( BANDS ), fluxes = FLUXES.copy(),
                errors = ERRORS.copy(), uplims = UPLIMS.copy(),
                aux = { 'logmstar' : np.nan, 'cov' : np.array( [ 1., np.nan ] ),
                        'tag' : 'a' } )
    obs.update( obs_overrides )
    return SimpleNamespace( logz = logz, loglikelihood_name = 'm.f',
                            _obs = obs )


class TestBayesFactorData :

    def _silent ( self, a, b ) :
        with warnings.catch_warnings( record = True ) as rec :
            warnings.simplefilter( 'always' )
            bayes_factor( a, b )
        return [ str( w.message ) for w in rec if 'different data' in str( w.message ) ]

    def test_identical_with_nan_is_silent ( self ) :
        assert self._silent( _run_like( 1. ), _run_like( 0. ) ) == []

    def test_different_fluxes_warn ( self ) :
        msg = self._silent( _run_like( 1. ), _run_like( 0., fluxes = 2 * FLUXES ) )
        assert len( msg ) == 1 and 'fluxes' in msg[0]

    def test_different_aux_warns ( self ) :
        other = _run_like( 0. )
        other._obs['aux'] = dict( other._obs['aux'], logmstar = 10. )
        msg = self._silent( _run_like( 1. ), other )
        assert len( msg ) == 1 and "aux_data['logmstar']" in msg[0]

    def test_missing_aux_warns ( self ) :
        other = _run_like( 0. )
        del other._obs['aux']
        assert len( self._silent( _run_like( 1. ), other ) ) == 1

    def test_different_bands_warn ( self ) :
        msg = self._silent( _run_like( 1. ), _run_like( 0., bands = 'GOODS.b' ) )
        assert len( msg ) == 1 and 'bands' in msg[0]

    def test_raw_floats_and_missing_obs_skip_check ( self ) :
        a = _run_like( 1. )
        b = SimpleNamespace( logz = 0., loglikelihood_name = 'm.f' )
        assert self._silent( a, b ) == []
        assert self._silent( 1., 0. ) == []


# ===========================================================================
# Parameter-file templates
# ===========================================================================

class TestTemplates :

    @pytest.mark.parametrize( 'mode', [ 'single', 'catalogue' ] )
    def test_template_formats_and_compiles ( self, mode, monkeypatch, tmp_path ) :
        # Generate the file through galapy-genparams itself rather than
        # formatting the template here, so that the test does not depend on
        # the number of fields of the template (the AGN branch has more).
        monkeypatch.chdir( tmp_path )
        argv = [ 'galapy-genparams', '--name', 'params', '-sfh', 'insitu' ]
        if mode == 'catalogue' :
            argv.append( '--catalogue' )
        monkeypatch.setattr( sys, 'argv', argv )
        Run._generate_parameter_file()
        text = ( tmp_path / 'params.py' ).read_text()
        compile( text, f'<{mode} template>', 'exec' )
        assert '\naux_data = None\n' in text
        assert '\nloglikelihood = None\n' in text
