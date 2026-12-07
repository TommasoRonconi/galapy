#------------------------------------------------------------------------------#
#                 Test of galapy.sampling.Results module.                       #
#------------------------------------------------------------------------------#
"""
Tests for the derived-property machinery of galapy.sampling.Results.

Covers:
- default derived quantities are all computed, tracked in ``_derived`` and
  exposed as attributes with the expected shapes (scalar -> (N,), SED -> 2D)
- add_property with a single callable + explicit name
- add_property with a single callable and automatic ``custom{N}`` naming
- add_property with a dict of callables
- add_property with an array-valued, finite quantity (linear avg attenuation)
  reachable through get_mean / get_quantile
- add_property input validation (non-callable, bad name type)
- dump / load round-trip preserves the custom derived quantities
- add_property ``label`` / ``log`` metadata: validation, name checks, storage,
  round-trip in memory, through HDF5 and pickle, objects pickled by older
  versions, and its use as default cosmetics in ``corner_derived``
"""

import pickle

import numpy as np
import pytest

from galapy.sampling import Run
from galapy.sampling.Results import Results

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

DEFAULT_DERIVED = [ 'SED', 'Mstar', 'Mdust', 'Mgas',
                    'Zstar', 'Zgas', 'SFR', 'TMC', 'TDD' ]

NSAMP = 6


@pytest.fixture( scope = 'module' )
def results () :
    """Build a small but valid Results instance from a known-good model point.

    The samples are taken at the centre of the prior (a configuration that is
    guaranteed to evaluate without raising ``RuntimeError``), tiled NSAMP times
    so that every sample is finite and the machinery can be exercised
    deterministically.
    """
    state = Run.initialize( BANDS, FLUXES, ERRORS, UPLIMS,
                            BANDS, dict( BASE_PARAMS ) )
    par0       = state.handler.par_prior.mean( axis = 1 )
    sample_res = np.tile( par0, ( NSAMP, 1 ) )
    return Results( state.model, state.handler,
                    sample_res, np.zeros( NSAMP ),
                    sample_weights = np.ones( NSAMP ),
                    data = state.data, noise = state.noise,
                    sampler_name = 'dynesty' )


# ---------------------------------------------------------------------------
# Default derived quantities
# ---------------------------------------------------------------------------

class TestDefaultProperties :

    def test_all_defaults_tracked ( self, results ) :
        assert results._derived == DEFAULT_DERIVED

    def test_defaults_are_attributes ( self, results ) :
        for k in DEFAULT_DERIVED :
            assert hasattr( results, k )

    def test_scalar_shapes ( self, results ) :
        for k in [ 'Mstar', 'Mdust', 'Mgas', 'Zstar', 'Zgas', 'SFR', 'TMC', 'TDD' ] :
            assert getattr( results, k ).shape == ( NSAMP, )

    def test_sed_is_2d ( self, results ) :
        assert results.SED.ndim == 2
        assert results.SED.shape[0] == NSAMP

    def test_defaults_are_finite ( self, results ) :
        # the prior-centre configuration is valid, so nothing is sentinel'd
        for k in DEFAULT_DERIVED :
            assert np.isfinite( getattr( results, k ) ).all()

    def test_temperatures_are_positive ( self, results ) :
        # TMC/TDD are only meaningful once get_emission (via SED) has run;
        # a positive temperature confirms the ordering dependency holds
        assert ( results.TMC > 0. ).all()
        assert ( results.TDD > 0. ).all()


# ---------------------------------------------------------------------------
# add_property
# ---------------------------------------------------------------------------

class TestAddProperty :

    def test_single_callable_named ( self, results ) :
        res = _fresh( results )
        added = res.add_property( lambda model : model.age, name = 'theage' )
        assert added == [ 'theage' ]
        assert 'theage' in res._derived
        assert res.theage.shape == ( NSAMP, )
        assert np.isfinite( res.theage ).all()

    def test_single_callable_autoname ( self, results ) :
        res = _fresh( results )
        res.add_property( lambda model : model.age )
        res.add_property( lambda model : model.sfh.Mstar( model.age ) )
        assert hasattr( res, 'custom0' ) and 'custom0' in res._derived
        assert hasattr( res, 'custom1' ) and 'custom1' in res._derived

    def test_dict_of_callables ( self, results ) :
        res = _fresh( results )
        added = res.add_property( {
            'a' : lambda model : model.age,
            'b' : lambda model : model.sfh.Mstar( model.age ),
        } )
        assert set( added ) == { 'a', 'b' }
        assert res.a.shape == ( NSAMP, )
        assert res.b.shape == ( NSAMP, )

    def test_array_valued_finite_attenuation ( self, results ) :
        res = _fresh( results )

        def avg_attenuation ( model ) :
            # linear average attenuation in [0,1]: finite by construction,
            # unlike the magnitude form returned by get_avgAtt()
            _ = model.get_emission( store_attenuation = True )
            return model.Aavg

        res.add_property( avg_attenuation, name = 'Aavg' )
        assert res.Aavg.ndim == 2
        assert res.Aavg.shape[0] == NSAMP
        assert np.isfinite( res.Aavg ).all()
        # reachable through the statistics helpers
        assert np.isfinite( res.get_mean( 'Aavg' ) ).all()
        assert np.isfinite( res.get_quantile( 'Aavg' ) ).all()

    def test_mean_of_scalar_custom ( self, results ) :
        res = _fresh( results )
        res.add_property( lambda model : model.age, name = 'theage' )
        # identical samples => weighted mean equals the common value
        assert np.isfinite( res.get_mean( 'theage' ) )
        np.testing.assert_allclose( res.get_mean( 'theage' ), res.theage[0] )

    def test_non_callable_raises ( self, results ) :
        res = _fresh( results )
        with pytest.raises( AttributeError ) :
            res.add_property( { 'bad' : 42 } )

    def test_bad_name_type_raises ( self, results ) :
        res = _fresh( results )
        with pytest.raises( TypeError ) :
            res.add_property( lambda model : model.age, name = 123 )


# ---------------------------------------------------------------------------
# Serialisation round-trip
# ---------------------------------------------------------------------------

class TestDumpLoad :

    def test_defaults_roundtrip ( self, results ) :
        ret = Results.load( results.dump() )
        assert ret._derived == results._derived
        for k in DEFAULT_DERIVED :
            np.testing.assert_array_equal( getattr( ret, k ), getattr( results, k ) )

    def test_custom_property_survives_roundtrip ( self, results ) :
        res = _fresh( results )
        res.add_property( lambda model : model.age, name = 'theage' )
        ret = Results.load( res.dump() )
        assert 'theage' in ret._derived
        np.testing.assert_array_equal( ret.theage, res.theage )

    def test_loaded_object_stats_work ( self, results ) :
        res = _fresh( results )
        res.add_property( lambda model : model.age, name = 'theage' )
        ret = Results.load( res.dump() )
        np.testing.assert_allclose( ret.get_mean( 'theage' ),
                                    res.get_mean( 'theage' ) )


# ---------------------------------------------------------------------------
# helper: a fresh, independent Results so per-test add_property calls do not
# leak into the module-scoped fixture
# ---------------------------------------------------------------------------

def _fresh ( results ) :
    return Results.load( results.dump() )


# ===========================================================================
# add_property: ``label`` / ``log`` metadata
# ===========================================================================

def _age ( model ) :
    return model.age


class _CountingFunc :
    """Callable that counts its evaluations (to check validation order)."""
    def __init__ ( self ) :
        self.ncalls = 0
    def __call__ ( self, model ) :
        self.ncalls += 1
        return model.age


class TestAddPropertyMeta :

    def test_single_callable_label_and_log ( self, results ) :
        res = _fresh( results )
        res.add_property( _age, name = 'theage', label = r't_\star', log = True )
        assert res._derived_meta['theage'] == { 'label' : r't_\star', 'log' : True }

    def test_automatic_name_gets_the_metadata ( self, results ) :
        res = _fresh( results )
        added = res.add_property( _age, label = 'a' )
        assert res._derived_meta[ added[0] ] == { 'label' : 'a' }

    def test_only_supplied_fields_are_stored ( self, results ) :
        res = _fresh( results )
        res.add_property( _age, name = 'a1', label = 'A' )
        res.add_property( _age, name = 'a2', log = False )
        res.add_property( _age, name = 'a3' )
        assert res._derived_meta['a1'] == { 'label' : 'A' }
        assert res._derived_meta['a2'] == { 'log' : False }
        assert 'a3' not in res._derived_meta

    def test_dict_form_with_subset ( self, results ) :
        res = _fresh( results )
        res.add_property( { 'a1' : _age, 'a2' : _age },
                          label = { 'a1' : 'A' }, log = { 'a2' : True } )
        assert res._derived_meta == { 'a1' : { 'label' : 'A' },
                                      'a2' : { 'log' : True } }

    def test_readding_updates_only_supplied_fields ( self, results ) :
        res = _fresh( results )
        res.add_property( _age, name = 'theage', label = 'A', log = True )
        res.add_property( _age, name = 'theage', log = False )
        assert res._derived_meta['theage'] == { 'label' : 'A', 'log' : False }

    def test_builtin_name_can_be_recomputed_with_metadata ( self, results ) :
        res = _fresh( results )
        res.add_property( lambda model : model.sfh.Mstar( model.age ),
                          name = 'Mstar', label = r'M_\ast' )
        assert res._derived.count( 'Mstar' ) == 1
        assert res._derived_meta['Mstar'] == { 'label' : r'M_\ast' }

    def test_dollars_are_stripped ( self, results ) :
        res = _fresh( results )
        res.add_property( _age, name = 'theage', label = r'$t_\star$' )
        assert res._derived_meta['theage']['label'] == r't_\star'

    def test_numpy_bool_is_accepted ( self, results ) :
        res = _fresh( results )
        res.add_property( _age, name = 'theage', log = np.bool_( True ) )
        assert res._derived_meta['theage']['log'] is True

    @pytest.mark.parametrize( 'kwargs, error', [
        ( dict( label = 3 ),                 TypeError ),
        ( dict( label = '' ),                ValueError ),
        ( dict( label = '$$' ),              ValueError ),
        ( dict( log = 1 ),                   TypeError ),
        ( dict( log = 'yes' ),               TypeError ),
        ( dict( label = { 'theage' : 'A' } ), TypeError ),
        ( dict( log = { 'theage' : True } ),  TypeError ),
    ] )
    def test_bad_single_metadata_raises ( self, results, kwargs, error ) :
        res = _fresh( results )
        with pytest.raises( error ) :
            res.add_property( _age, name = 'theage', **kwargs )

    @pytest.mark.parametrize( 'kwargs, error', [
        ( dict( label = 'A' ),               TypeError ),
        ( dict( log = True ),                TypeError ),
        ( dict( label = { 'other' : 'A' } ), KeyError ),
        ( dict( log = { 'other' : True } ),  KeyError ),
        ( dict( label = { 'a1' : 3 } ),      TypeError ),
    ] )
    def test_bad_dict_metadata_raises ( self, results, kwargs, error ) :
        res = _fresh( results )
        with pytest.raises( error ) :
            res.add_property( { 'a1' : _age }, **kwargs )

    @pytest.mark.parametrize( 'name', [
        'weights', 'samples', 'size', 'logz', 'derived', 'derived_meta',
        'params', 'get_mean', '_derived', '',
        'a/b', 'a|b',
    ] )
    def test_reserved_or_malformed_names_raise ( self, results, name ) :
        res = _fresh( results )
        with pytest.raises( ValueError ) :
            res.add_property( _age, name = name )
        # nothing was computed or registered
        assert name not in res._derived

    def test_validation_happens_before_computation ( self, results ) :
        res = _fresh( results )
        f = _CountingFunc()
        with pytest.raises( TypeError ) :
            res.add_property( f, name = 'theage', label = 3 )
        with pytest.raises( KeyError ) :
            res.add_property( { 'theage' : f }, log = { 'other' : True } )
        with pytest.raises( ValueError ) :
            res.add_property( { 'theage' : f, 'weights' : f } )
        assert f.ncalls == 0
        assert 'theage' not in res._derived
        assert 'theage' not in res._derived_meta


class TestMetaSerialisation :

    def test_memory_roundtrip ( self, results ) :
        res = _fresh( results )
        res.add_property( _age, name = 'theage', label = 'A', log = True )
        ret = Results.load( res.dump() )
        assert ret._derived_meta == { 'theage' : { 'label' : 'A', 'log' : True } }

    def test_no_aliasing_between_copies ( self, results ) :
        res = _fresh( results )
        res.add_property( _age, name = 'theage', label = 'A' )
        dumped = res.dump()
        ret = Results.load( dumped )
        ret.add_property( _age, name = 'theage', label = 'B' )
        dumped['derived_meta']['theage']['label'] = 'C'
        assert res._derived_meta['theage']['label'] == 'A'
        assert ret._derived_meta['theage']['label'] == 'B'

    def test_hdf5_roundtrip ( self, results, tmp_path ) :
        from galapy.io.hdf5 import write_to_hdf5, load_from_hdf5
        res = _fresh( results )
        res.add_property( { 'a1' : _age, 'a2' : _age },
                          label = { 'a1' : r'L_\mathrm{bol}' },
                          log = { 'a1' : True, 'a2' : False } )
        outfile = str( tmp_path / 'res.hdf5' )
        write_to_hdf5( outfile, metadata = {}, hard = True,
                       results = res.dump() )
        ret = Results.load( load_from_hdf5( outfile )['results'] )
        assert ret._derived_meta == { 'a1' : { 'label' : r'L_\mathrm{bol}',
                                               'log' : True },
                                      'a2' : { 'log' : False } }
        # HDF5 hands back numpy.bool_: load casts it to a Python bool
        assert type( ret._derived_meta['a1']['log'] ) is bool
        np.testing.assert_array_equal( ret.a1, res.a1 )

    def test_hdf5_roundtrip_without_metadata ( self, results, tmp_path ) :
        from galapy.io.hdf5 import write_to_hdf5, load_from_hdf5
        outfile = str( tmp_path / 'res.hdf5' )
        write_to_hdf5( outfile, metadata = {}, hard = True,
                       results = _fresh( results ).dump() )
        ret = Results.load( load_from_hdf5( outfile )['results'] )
        assert ret._derived_meta == {}

    def test_load_drops_malformed_fields ( self, results ) :
        res = _fresh( results )
        res.add_property( { 'a1' : _age, 'a2' : _age } )
        d = res.dump()
        d['derived_meta'] = {
            'a1'      : { 'label' : None, 'log' : np.bool_( True ) },
            'a2'      : { 'label' : 'A',  'log' : 'none' },
            'missing' : { 'label' : 'X' },
        }
        ret = Results.load( d )
        assert ret._derived_meta == { 'a1' : { 'log' : True },
                                      'a2' : { 'label' : 'A' } }

    def test_old_dictionary_without_metadata_loads ( self, results ) :
        d = _fresh( results ).dump()
        d.pop( 'derived_meta' )
        ret = Results.load( d )
        assert ret._derived_meta == {}

    def test_pickle_roundtrip ( self, results ) :
        res = _fresh( results )
        res.add_property( _age, name = 'theage', label = 'A', log = True )
        ret = pickle.loads( pickle.dumps( res ) )
        assert ret._derived_meta == { 'theage' : { 'label' : 'A', 'log' : True } }

    @pytest.mark.parametrize( 'missing', [
        ( '_derived_meta', ),
        ( '_derived_meta', 'loglikelihood_name' ),
        ( '_derived_meta', 'loglikelihood_name', '_derived' ),
    ], ids = [ 'version<=v0.6.2', 'version<=v0.6.1', 'version<=v0.6.0' ] )
    def test_objects_pickled_by_older_versions ( self, results, missing ) :
        # kept for backward compatibility (version<=v0.6.2): simulate the
        # pickles of those versions by removing the attributes they did not
        # have before pickling.
        from galapy.sampling.Results import _default_loglikelihood_name
        res = _fresh( results )
        for attr in missing :
            delattr( res, attr )
        ret = pickle.loads( pickle.dumps( res ) )
        assert ret._derived_meta == {}
        assert ret._derived == DEFAULT_DERIVED
        assert ret.loglikelihood_name == _default_loglikelihood_name
        ret.dump()
        ret.add_property( _age, name = 'theage', label = 'A' )
        assert ret._derived_meta == { 'theage' : { 'label' : 'A' } }


# ===========================================================================
# corner_derived: default cosmetics from the stored metadata
# ===========================================================================

NSCAT = 40

@pytest.fixture( scope = 'module' )
def scattered_results () :
    """A Results instance whose samples scatter around the prior centre.

    getdist drops parameters with no scatter, so the tiled ``results`` fixture
    cannot be used for triangle plots.
    """
    state = Run.initialize( BANDS, FLUXES, ERRORS, UPLIMS,
                            BANDS, dict( BASE_PARAMS ) )
    prior = state.handler.par_prior
    par0  = prior.mean( axis = 1 )
    width = prior[:, 1] - prior[:, 0]
    rng   = np.random.default_rng( 42 )
    sample_res = par0 + 0.05 * width * rng.standard_normal( ( NSCAT, len( par0 ) ) )
    res = Results( state.model, state.handler,
                   sample_res, -rng.random( NSCAT ),
                   sample_weights = np.ones( NSCAT ),
                   data = state.data, noise = state.noise,
                   sampler_name = 'dynesty' )
    res.add_property( {
        'Mtwo' : lambda model : 2. * model.sfh.Mstar( model.age ),
        'tage' : lambda model : model.age,
    } )
    return res


def _diag_titles ( res, **kwargs ) :
    import matplotlib.pyplot as plt
    from galapy.analysis.plot import corner_derived
    fig, axes = corner_derived( res, **kwargs )
    titles = [ axes[i, i].get_title() for i in range( len( axes ) ) ]
    plt.close( fig )
    return titles


class TestCornerDerivedMeta :

    def _fresh_scattered ( self, scattered_results ) :
        return Results.load( scattered_results.dump() )

    def test_fallbacks_without_metadata ( self, scattered_results ) :
        res = self._fresh_scattered( scattered_results )
        t_mstar, t_mtwo, t_tage = _diag_titles(
            res, which_keys = [ 'Mstar', 'Mtwo', 'tage' ] )
        assert r'\log_{10}\!\left(M_\star\right)' in t_mstar
        assert r'\mathrm{Mtwo}' in t_mtwo and r'\log_{10}' not in t_mtwo
        assert r'\mathrm{tage}' in t_tage

    def test_stored_metadata_is_used ( self, scattered_results ) :
        res = self._fresh_scattered( scattered_results )
        res.add_property( lambda model : 2. * model.sfh.Mstar( model.age ),
                          name = 'Mtwo', label = r'2M_\star', log = True )
        res.add_property( lambda model : model.age, name = 'tage',
                          label = r't_\mathrm{age}' )
        t_mtwo, t_tage = _diag_titles( res, which_keys = [ 'Mtwo', 'tage' ] )
        assert r'\log_{10}\!\left(2M_\star\right)' in t_mtwo
        assert r't_\mathrm{age}' in t_tage and r'\log_{10}' not in t_tage

    def test_fields_resolve_separately_for_builtins ( self, scattered_results ) :
        # only ``log`` stored for Mstar: the built-in label must survive
        res = self._fresh_scattered( scattered_results )
        res.add_property( lambda model : model.sfh.Mstar( model.age ),
                          name = 'Mstar', log = False )
        ( t_mstar, ) = _diag_titles( res, which_keys = [ 'Mstar' ] )
        assert r'M_\star' in t_mstar and r'\log_{10}' not in t_mstar

    def test_arguments_override_stored_metadata ( self, scattered_results ) :
        res = self._fresh_scattered( scattered_results )
        res.add_property( lambda model : 2. * model.sfh.Mstar( model.age ),
                          name = 'Mtwo', label = r'2M_\star', log = True )
        ( t_mtwo, ) = _diag_titles( res, which_keys = [ 'Mtwo' ],
                                    labels = { 'Mtwo' : 'X' },
                                    log_scale = [] )
        assert t_mtwo.startswith( '$ X =' )

    def test_metadata_survives_dump_load_into_plot ( self, scattered_results ) :
        res = self._fresh_scattered( scattered_results )
        res.add_property( lambda model : model.age, name = 'tage',
                          label = r't_\mathrm{age}', log = True )
        ret = Results.load( res.dump() )
        ( t_tage, ) = _diag_titles( ret, which_keys = [ 'tage' ] )
        assert r'\log_{10}\!\left(t_\mathrm{age}\right)' in t_tage
