"""
Tests for galapy.analysis.model_comparison: classification of log Bayes
factors (jeffreys_scale) and handling of non-finite evidences (bayes_factor).

The positive paths of bayes_factor (raw floats, Results-like objects,
likelihood-provenance warnings) are covered in Test_CustomLikelihood.py.
"""

import warnings

import numpy
import pytest

from galapy.analysis.model_comparison import bayes_factor, jeffreys_scale


# ===========================================================================
# jeffreys_scale
# ===========================================================================

class TestJeffreysScale :

    @pytest.mark.parametrize( 'log_bf, label', [
        ( 0.,    'Inconclusive' ),
        ( 0.999, 'Inconclusive' ),
        ( 1.0,   'Moderate' ),
        ( 2.499, 'Moderate' ),
        ( 2.5,   'Strong' ),
        ( 4.999, 'Strong' ),
        ( 5.0,   'Decisive' ),
        ( 50.,   'Decisive' ),
    ] )
    def test_bands_and_boundaries ( self, log_bf, label ) :
        # each band includes its lower threshold
        assert jeffreys_scale( log_bf ) == \
            f'{label} evidence in favour of model 1'
        if log_bf != 0. :
            assert jeffreys_scale( -log_bf ) == \
                f'{label} evidence in favour of model 2'

    def test_sign_selects_favoured_model ( self ) :
        assert jeffreys_scale( 3. ).endswith( 'model 1' )
        assert jeffreys_scale( -3. ).endswith( 'model 2' )

    def test_zero_and_negative_zero ( self ) :
        # -0.0 >= 0 is True: both zeros point to model 1
        assert jeffreys_scale( 0. ).endswith( 'model 1' )
        assert jeffreys_scale( -0. ).endswith( 'model 1' )

    def test_numpy_scalar ( self ) :
        assert jeffreys_scale( numpy.float64( 3. ) ) == \
            'Strong evidence in favour of model 1'

    def test_infinite ( self ) :
        assert jeffreys_scale( numpy.inf ) == \
            'Decisive evidence in favour of model 1'
        assert jeffreys_scale( -numpy.inf ) == \
            'Decisive evidence in favour of model 2'

    @pytest.mark.parametrize( 'nan', [ float( 'nan' ), numpy.nan,
                                       numpy.float64( 'nan' ) ] )
    def test_nan_raises ( self, nan ) :
        # NaN fails every threshold comparison: it must not be reported as
        # 'Decisive evidence in favour of model 2'
        with pytest.raises( ValueError, match = 'NaN' ) :
            jeffreys_scale( nan )


# ===========================================================================
# bayes_factor: non-finite evidences
# ===========================================================================

class TestBayesFactorNonFinite :

    @pytest.mark.parametrize( 'z1, z2', [
        ( numpy.nan, 1. ),
        ( 1., numpy.nan ),
        ( numpy.nan, numpy.nan ),
        ( numpy.nan, numpy.inf ),
    ] )
    def test_nan_raises ( self, z1, z2 ) :
        with pytest.raises( ValueError, match = 'NaN' ) :
            bayes_factor( z1, z2 )

    @pytest.mark.parametrize( 'z', [ numpy.inf, -numpy.inf ] )
    def test_same_infinity_raises ( self, z ) :
        with pytest.raises( ValueError, match = 'undefined' ) :
            bayes_factor( z, z )

    @pytest.mark.parametrize( 'z1, z2, expected', [
        ( 0., -numpy.inf, numpy.inf ),
        ( -numpy.inf, 0., -numpy.inf ),
        ( numpy.inf, 0., numpy.inf ),
        ( numpy.inf, -numpy.inf, numpy.inf ),
    ] )
    def test_infinite_warns ( self, z1, z2, expected ) :
        with pytest.warns( UserWarning, match = 'Infinite log-evidence' ) :
            log_bf = bayes_factor( z1, z2 )
        assert log_bf == expected

    def test_finite_does_not_warn ( self ) :
        with warnings.catch_warnings() :
            warnings.simplefilter( 'error' )
            assert bayes_factor( -10., -12.5 ) == pytest.approx( 2.5 )

    def test_numpy_scalars ( self ) :
        assert bayes_factor( numpy.float64( 3. ), numpy.float64( 1. ) ) == \
            pytest.approx( 2. )
