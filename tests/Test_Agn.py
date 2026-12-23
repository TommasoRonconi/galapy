
#------------------------------------------------------------------------------#
#                  Test of galapy.ActiveGalacticNucleus module.
#------------------------------------------------------------------------------#

"""

Testing the Class "AGN" implementing the AGN contribution by loading templates 
from Fritz et al., 2006"

The AGN is divided into 3 components:

  -  Accretion disk around the central SMBH
  -  Scattered emission by the surrounding dusty torus
  -  Thermal dust emission associated to the dusty torus

The templates are computed accounting for the variation of 6 structural 
parameters:


  - cl : the covering angle of the torus 
  - al, be : parameters of the dust density distribution in spherical 
             coordinates.
  - rm : the ratio between the maximum to minimum radii of the dusty torus;
  - ta : the optical depth at 9.7 micrometers;
  - ia : the angle between the rotation axis and the line-of-sight

"""


# External imports
import numpy as np
import pytest

# Internal imports
import galapy
from galapy import ActiveGalacticNucleus as gpagn
from galapy.AGN_core.Fritz2006 import Fritz2006, find_template_par, agn_build_params
from galapy.AGN_core.Panchromatic import Panchromatic, agn_jets, get_view_fact
from galapy.internal.constants import Ang_to_keV, Lsun
from galapy.internal.utils import trap_int

# Shared lgrid used throughout
_LGRID = np.logspace(0, 10, 500)

# Lbol used in the Panchromatic tests (1e44 erg/s in L☉), the value the
# reference emissions below were computed with.
_LBOL_LSOL = 1.e+44 / Lsun

def check_2leveldict_approxequal ( A, B ) :
    return np.all([
        va == pytest.approx( vb )
        for va, vb in zip( A.values(), B.values() )
    ])
        

def test_agn_wrong_key () :

    """
    Invalid key should report an error.

    """

    key = 'wrong key'
    with pytest.raises( AttributeError, match = f"Parameter '{key}' is not a valid template parameter."):
        find_template_par( key, 1. )

#------------------------------------------------------------------------------#

def test_agn_nearest_params () :

    """
    If a key is not present, the nearest one will be chosen.

    """

    assert find_template_par( 'ct', 45. ) == 40

#------------------------------------------------------------------------------#

def test_agn_build_params () :

    """
    Check the module parameters after setting some different from default ones.

    """

    assert check_2leveldict_approxequal(
        agn_build_params( 1.e-3 ),
        { 'fAGN': 0.001,
          'template': { 'ct': 40,
                        'al': 0.0,
                        'be': -0.5,
                        'ta': 6.0,
                        'rm': 60,
                        'ia': 0.001 } }
    )

    assert check_2leveldict_approxequal(
        agn_build_params( 1.e-3, ct = 60 ),
        { 'fAGN': 0.001,
          'template': { 'ct': 60,
                        'al': 0.0,
                        'be': -0.5,
                        'ta': 6.0,
                        'rm': 60,
                        'ia': 0.001 } }
    )

#------------------------------------------------------------------------------#

@pytest.fixture
def agn () :
    """Fritz2006 AGN instance shared across tests."""
    return gpagn.AGN( _LGRID, model = 'Fritz2006', do_Xray = True )
 
#------------------------------------------------------------------------------#

def test_agn_init ( agn ) :

    """
    Check the correct initialiation of the class.
    
    """

    assert isinstance( agn, galapy.ActiveGalacticNucleus.AGN )

#------------------------------------------------------------------------------#

def test_agn_compute_X_template ():

    """
    lgrid must start below 6 Angstrom (~2 keV) when do_Xray=True.

    """

    with pytest.raises( RuntimeError, match =
                        "Cannot build the X-ray spectrum for "
                        "a wavelength grid starting at lambda > "
                        "6 Angstrom ~ 2 keV! "
                        "Set a smaller `lmin` value." ):
        gpagn.AGN( np.logspace( 2, 10, 500 ), model = 'Fritz2006', do_Xray = True )

#------------------------------------------------------------------------------#

def test_agn_set_parameters (agn) :

    """
    Set the class parameters.
    
    """

    agn.set_parameters( fAGN = 0.1, ia = 65.1 )
    assert check_2leveldict_approxequal(
        agn.params,
        { 'fAGN': 0.1,
          'template': { 'ct': 40,
                        'al': 0.0,
                        'be': -0.5,
                        'ta': 6.0,
                        'rm': 60,
                        'ia': 60.1 } }
    )

#------------------------------------------------------------------------------#

def test_agn_emission (agn):

    """
    Check Fritz2006 AGN emission values at reference wavelengths.
    Last point (1e8 Ang) is outside the template domain and must be zero.

    """

    ll = np.logspace( 0, 8, 5 )     # [1, 1e2, 1e4, 1e6, 1e8] Ang
    em = agn.emission( ll, 1.e+12 )
    assert em.shape == ll.shape
    assert not np.any( np.isnan( em ) )
    assert np.all( em >= 0. )
    expected = np.array( [ 7.56985544e+09, 1.18091098e-14,
                            1.84215088e-05, 5.14417599e+01,
                            0.00000000e+00 ] )
    np.testing.assert_allclose( em, expected, rtol = 1e-5 )


def test_agn_fritz_components_finite ( agn ) :

    """
    The default template is edge-on: its hidden disk contains values below
    1e-99, written in the file without the exponent 'E' (e.g. '1.0441-116').
    All the components must be read as finite numbers, and sum to the total.

    """

    core = agn.core
    for comp in ( core.tot, core.ther, core.scat, core.disk ) :
        assert np.all( np.isfinite( comp ) )
    assert np.all( core.disk >= 0. )
    np.testing.assert_allclose( core.ther + core.scat + core.disk, core.tot,
                                rtol = 0., atol = 1.e-4 * core.tot.max() )


def test_agn_default_model_is_panchromatic () :

    """Without an explicit model the wrapper builds Panchromatic, like GXY."""

    agn = gpagn.AGN( _LGRID )
    assert agn.model == 'Panchromatic'
    assert isinstance( agn.core, Panchromatic )


def test_agn_invalid_model () :

    """
    Requesting an unknown AGN model should raise RuntimeError.

    """

    with pytest.raises( RuntimeError, match = 'not available' ) :
        gpagn.AGN( _LGRID, model = 'NonExistent' )


# ===========================================================================
# Panchromatic model
# ===========================================================================

@pytest.fixture
def agn_pan () :
    """Panchromatic AGN instance shared across tests."""
    return gpagn.AGN( _LGRID, model = 'Panchromatic', Lbol = _LBOL_LSOL )


def test_agn_panchromatic_init ( agn_pan ) :

    """Panchromatic wrapper builds correctly."""

    assert isinstance( agn_pan, galapy.ActiveGalacticNucleus.AGN )
    assert isinstance( agn_pan.core, Panchromatic )
    assert agn_pan.params['model'] == 'Panchromatic'


def test_agn_panchromatic_components_are_arrays () :

    """Every emission component is initialised as an array, X-ray included."""

    core = Panchromatic( _LGRID, do_Xray = True )
    for key, comp in core.components.items() :
        assert isinstance( comp, np.ndarray ), key
        assert comp.shape == _LGRID.shape, key


def test_agn_panchromatic_params ( agn_pan ) :

    """Panchromatic params dict exposes all expected physical parameters."""

    expected = { 'Lbol', 'theta_view', 'delta', 'TH', 'Delta', 'EBV', 'RL' }
    assert expected <= set( agn_pan.params.keys() )


def test_agn_panchromatic_set_parameters ( agn_pan ) :

    """set_parameters updates the internal state without error."""

    agn_pan.set_parameters( Lbol = 1.e+13, theta_view = 0.5 )
    assert agn_pan.params['Lbol'] == pytest.approx( 1.e+13 )
    assert agn_pan.params['theta_view'] == pytest.approx( 0.5 )


def test_agn_panchromatic_emission ( agn_pan ) :

    """Panchromatic emission at the default viewing angle matches reference
    values from the X-rays to the radio."""

    ll = np.logspace( 0, 11, 23 )
    em = agn_pan.emission( ll )
    assert agn_pan.params['theta_view'] == pytest.approx( 0.576 )
    assert em.shape == ll.shape
    assert not np.any( np.isnan( em ) )
    assert np.all( em >= 0. )
    expected = np.array( [ 1.61999988e+09, 4.18597620e+08, 1.07782113e+08,
                           3.26292449e+07, 1.26539896e+07, 1.13903942e+07,
                           1.29765210e+07, 2.67906541e+06, 3.13511539e+05,
                           2.42198898e+05, 5.87753597e+04, 1.92505703e+04,
                           8.00730286e+01, 5.56578397e+01, 3.61949973e+01,
                           1.60280814e+01, 6.02756168e+00, 1.93650059e+00,
                           5.42809804e-01, 1.41481575e-01, 3.59082152e-02,
                           9.04175262e-03, 2.27206178e-03 ] )
    np.testing.assert_allclose( em, expected, rtol = 1e-5 )


def test_agn_panchromatic_emission_face_on ( agn_pan ) :

    """Panchromatic emission seen down the jet axis matches reference values."""

    ll = np.logspace( 0, 8, 20 )
    em = agn_pan.emission( ll, theta_view = 0. )
    expected = np.array( [ 1.61999988e+09, 5.19273320e+08, 1.64613960e+08,
                           5.81798397e+07, 2.53978074e+07, 1.54785172e+07,
                           1.69420316e+07, 1.97850723e+07, 7.11543056e+06,
                           1.09874005e+06, 3.02167682e+05, 5.62097334e+05,
                           4.62320995e+05, 2.05006655e+05, 5.71174739e+04,
                           1.52358810e+04, 3.69166172e+03, 8.02161602e+02,
                           1.54637511e+02, 2.70997754e+01 ] )
    np.testing.assert_allclose( em, expected, rtol = 1e-5 )


@pytest.mark.parametrize( 'theta', [ 0.1, 0.6, 1.4 ] )
def test_panchromatic_jets_radio_loudness ( theta ) :

    """At 5 GHz the jets towards theta_view are RL times the intrinsic
    L_nu(2500 Angstrom) of the disk seen at 30 degrees."""

    c = 2.99792458e+18
    core = Panchromatic( _LGRID, do_Xray = False, RL = 3.e+3, theta_view = theta )
    l5 = np.array( [ c / 5.e+9 ] )
    core( l5 )
    nuL5 = core.components['jets_obs'][0]
    Lnu2500 = core.disk.iso( 2500. ) * get_view_fact( np.radians( 30. ) ) * 2500. / c
    assert nuL5 / ( 5.e+9 * Lnu2500 ) == pytest.approx( 3.e+3, rel = 1.e-10 )


def test_panchromatic_jets_grid_independent () :

    """The jets do not depend on the wavelength grid of the caller."""

    fine = np.logspace( -3, 12, 20000 )
    coarse = np.r_[ 1., np.logspace( 1.66, 10., 300 ) ]
    for theta in ( 0.1, 0.576 ) :
        f = Panchromatic( fine, do_Xray = False, theta_view = theta ); f( fine )
        c = Panchromatic( coarse, do_Xray = False, theta_view = theta ); c( coarse )
        y = np.interp( np.log( coarse ), np.log( fine ), f.components['jets_obs'] )
        visible = c.components['jets_obs'] > 1.e-6 * c.components['jets_obs'].max()
        np.testing.assert_allclose( c.components['jets_obs'][visible], y[visible], rtol = 1.e-3 )


def test_panchromatic_jets_doppler_shift () :

    """The core spectrum is shifted as a whole by the Doppler factor delta:
    lambda L_lambda(nu; delta) = delta^3 lambda L_lambda(nu / delta; 1)."""

    jets = agn_jets()
    G = jets.glorentz
    jets.set_params( theta_view = np.arccos( ( G - 1. ) / np.sqrt( G * G - 1. ) ) )
    assert jets.doppler( jets.theta_view ) == pytest.approx( 1., rel = 1.e-12 )
    nu = np.logspace( 7., 15., 50 )
    for theta in ( 0., 0.1, 0.6, 1.4 ) :
        d = jets.doppler( theta )
        rest = jets.core( nu / d )
        moving = agn_jets( theta_view = theta ).core( nu )
        np.testing.assert_allclose( moving, d**3 * rest, rtol = 1.e-12 )


def test_panchromatic_jets_core_dominance () :

    """The core-to-lobe ratio at 5 GHz decreases with the viewing angle, and
    the default AGN, seen at 33 degrees, has a negligible jet contribution at
    2.4e5 Angstrom."""

    jets = agn_jets()
    ratio = [ ( jets.set_params( theta_view = t ), jets.core( 5.e+9 ) / jets.lobes( 5.e+9 ) )[1]
              for t in np.linspace( 0., 0.5 * np.pi, 30 ) ]
    assert np.all( np.diff( ratio ) < 0. )
    core = Panchromatic( _LGRID, do_Xray = False )
    core( np.array( [ 2.4e+5 ] ) )
    comps = core.components
    assert comps['jets_obs'][0] < 1.e-3 * ( comps['disk_obs'][0] + comps['dust_obs'][0] )


def test_panchromatic_xray_bolometric_correction () :

    """K_X = Lbol / L_X follows Duras et al. (2020), Eq. 2, general sample."""

    core = Panchromatic( _LGRID, do_Xray = True )
    for logL in ( 9., 10.4, 12., 13. ) :
        core.set_parameters( Lbol = 10.**logL )
        expected = 10.96 * ( 1. + ( logL / 11.93 )**17.79 )
        assert core.xray.get_normalization() == pytest.approx( expected, rel = 1e-10 )


def test_panchromatic_xray_normalisation () :

    """The corona luminosity between 1.24 and 6.2 Angstrom [2-10 keV] is
    Lbol / K_X(Lbol)."""

    band = np.logspace( np.log10( Ang_to_keV( 10. ) ), np.log10( Ang_to_keV( 2. ) ), 20001 )
    ll = np.union1d( np.logspace( -3, 12, 3001 ), band )
    w = np.isin( ll, band )
    for logL in ( 9., 11., 13. ) :
        core = Panchromatic( ll, Lbol = 10.**logL )
        core( ll )
        LX = trap_int( np.log( ll[w] ), core.components['xray_obs'][w] )
        assert LX == pytest.approx( 10.**logL / core.xray.get_normalization(), rel = 1.e-4 )


def test_panchromatic_xray_grid_independent () :

    """The corona does not depend on the grid: on a grid without points
    between 1.24 and 6.2 Angstrom, or starting beyond them, it is the corona
    of a fine grid at the same wavelengths."""

    for coarse in ( np.logspace( 0, 10, 11 ), np.logspace( 2, 10, 33 ) ) :
        fine = np.union1d( np.logspace( -3, 12, 6001 ), coarse )
        f = Panchromatic( fine ); f( fine )
        c = Panchromatic( coarse ); c( coarse )
        idx = np.searchsorted( fine, coarse )
        assert np.all( np.isfinite( c.components['xray_obs'] ) )
        np.testing.assert_allclose( c.components['xray_obs'], f.components['xray_obs'][idx],
                                    rtol = 1.e-12 )


def test_panchromatic_xray_rolloff () :

    """Towards long wavelengths the corona declines around lcut = 125
    Angstrom, where it is half the power law with the exponential cut-off; it
    has no steps."""

    ll = np.logspace( -3, 4, 40000 )
    core = Panchromatic( ll )
    core( ll )
    x = core.xray
    E = Ang_to_keV( ll )
    pl = x.Lnorm * x.N * E**( 2. - x.gamma ) * np.exp( -E / x.Ecut )
    ratio = core.components['xray_obs'] / pl
    assert np.interp( np.log( 125. ), np.log( ll ), ratio ) == pytest.approx( 0.5, rel = 1.e-4 )
    assert ratio[ ll < 12.5 ].min() > 0.999
    y = np.log10( core.components['xray_obs'] )
    assert np.abs( np.diff( y, 2 ) ).max() < 1.e-5


def test_panchromatic_xray_options () :

    """Without do_Xray there is no corona; an unknown normalisation is
    rejected; a model with a corona survives a pickle round trip."""

    import pickle
    from galapy.AGN_core.Panchromatic import agn_xray
    core = Panchromatic( _LGRID, do_Xray = False )
    assert core.xray is None and 'xray_obs' not in core.components
    with pytest.raises( ValueError ) :
        agn_xray( norm = 'MIR' )
    core = Panchromatic( _LGRID )
    em = core( _LGRID, Lbol = 1.e+12 )
    new = pickle.loads( pickle.dumps( core ) )
    np.testing.assert_array_equal( new( _LGRID ), em )


def test_gxy_agn_xray_finite () :

    """A galaxy with the AGN and the X-ray has a finite SED and finite fluxes
    in the UV and optical bands, on the full and on a reduced wavelength grid
    of the default SSP library."""

    from galapy.Galaxy import PhotoGXY
    from galapy.PhotometricSystem import PMS
    bands = ( 'GALEX.FUV', 'GALEX.NUV', 'SDSS.u', 'SDSS.g', 'SDSS.r', 'SDSS.i', 'SDSS.z' )
    for lstep in ( None, 4 ) :
        for z in ( 0., 2. ) :
            gxy = PhotoGXY( pms = PMS( *bands ), redshift = z, lstep = lstep,
                            do_AGN = True, do_Xray = True )
            assert np.all( np.isfinite( gxy.get_SED() ) )
            assert np.all( np.isfinite( gxy.photoSED() ) )


def test_panchromatic_dust_rayleigh_jeans_slope () :

    """Far-IR dust emission: beyond 4e5 Angstrom it decreases as the
    Rayleigh-Jeans tail of a modified black body with emissivity index
    beta = 1.5 (Mullaney et al. 2011), lambda L_lambda ~ lambda**-(3 + beta)."""

    core = Panchromatic( _LGRID, do_Xray = False )
    ll = np.array( [ 1.e+7, 2.e+7 ] )
    lL = core.dust( ll )
    slope = np.log( lL[1] / lL[0] ) / np.log( ll[1] / ll[0] )
    assert slope == pytest.approx( -4.5, abs = 0.02 )


def _panchromatic_energy_out ( core, ll ) :
    """Luminosity leaving the AGN in all directions, in units of Lbol: disk
    (direct and scattered) and dust emission integrated over ln(lambda) and
    averaged over the sphere. The average over theta uses Gauss-Legendre
    nodes on each side of the sharp torus edge, independently of the
    quadrature of the model."""
    edge = 0.5 * np.pi - core.attn.Delta
    x, w = np.polynomial.legendre.leggauss( 64 )
    lnl, out = np.log( ll ), 0.
    for a, b in ( ( 0., edge ), ( edge, 0.5 * np.pi ) ) :
        if b <= a :
            continue
        theta = a + 0.5 * ( b - a ) * ( x + 1. )
        for t, wt in zip( theta, 0.5 * ( b - a ) * w * np.sin( theta ) ) :
            core( ll, theta_view = t )
            out += wt * trap_int( lnl, core.components['disk_obs'] +
                                  core.components['dust_obs'] )
    return out / core.disk.Lbol


@pytest.mark.parametrize( 'kwargs', [
    {}, { 'EBV' : 1. }, { 'Delta' : 0. }, { 'Delta' : 1.4 }, { 'Delta' : 0.5 * np.pi },
    { 'N0' : None }, { 'N0' : None, 'Delta' : 1.4 }, { 'fsc' : 0. },
    { 'fhot' : 0. }, { 'fhot' : 1. }, { 'TH' : 800. }, { 'TH' : 2000. },
    { 'delta' : 0.5 }, { 'sil_ret' : 0. }, { 'sil_ret' : 1. },
    { 'sil_abs' : -2., 'sil_ret' : 0. }, { 'N0' : None, 'sil_ret' : 0. },
    { 'fhot' : 1., 'sil_ret' : 0. }, { 'sil_abs' : 0. }, { 'sil_abs' : 0., 'sil_ret' : 0. },
    { 'N0' : None, 'Delta' : 0.5 * np.pi, 'tau_hot' : 20., 'sil_ret' : 0. },
] )
def test_panchromatic_energy_conservation ( kwargs ) :

    """The disk light absorbed by the torus and the polar dust is re-emitted
    by the dust: the luminosity leaving the AGN in all directions equals
    Lbol."""

    ll = np.logspace( -3, 12, 10000 )
    core = Panchromatic( ll, Lbol = _LBOL_LSOL, do_Xray = False, **kwargs )
    assert _panchromatic_energy_out( core, ll ) == pytest.approx( 1., abs = 2.e-4 )


def test_panchromatic_type2_disk_is_scattered_light () :

    """Behind a sharp-edged torus only the scattered light of the disk is
    observed; with the soft edge the type-2 disk is below 1% of the type-1
    disk at 2500 Angstrom."""

    ll = np.array( [ 2000., 2500., 3000. ] )
    core = Panchromatic( ll, do_Xray = False, N0 = None, Delta = np.radians( 40. ),
                         theta_view = np.radians( 75. ) )
    core( ll )
    scattered = core.fsc * core.disk.iso( ll ) * ( 1. - core._f1 * core.attn._Av( ll ) )
    np.testing.assert_allclose( core.components['disk_obs'], scattered, rtol = 1.e-6 )
    soft = Panchromatic( ll, do_Xray = False, Delta = np.radians( 40. ) )
    type1 = ( soft( ll, theta_view = np.radians( 30. ) ), soft.components['disk_obs'][1] )[1]
    type2 = ( soft( ll, theta_view = np.radians( 88.6 ) ), soft.components['disk_obs'][1] )[1]
    assert type2 < 1.e-2 * type1


def test_panchromatic_dust_anisotropy () :

    """The hot dust and the disk are seen mostly through the torus opening:
    the ratio of the average type-1 and type-2 emission, disk plus dust, is
    large at 2.2e4 Angstrom and close to one in the mid-IR (Hoenig et al.
    2011, whose 1:1 type ratio corresponds to Delta = 30 deg)."""

    ll = np.array( [ 2.2e+4, 1.5e+5 ] )
    core = Panchromatic( ll, do_Xray = False, Delta = np.radians( 30. ) )
    avg = { True : np.zeros( 2 ), False : np.zeros( 2 ) }
    for t in np.radians( np.arange( 1., 90., 2. ) ) :
        core( ll, theta_view = t )
        avg[ core._P.item() > 0.5 ] += np.sin( t ) * ( core.components['disk_obs'] +
                                                       core.components['dust_obs'] )
    w1 = sum( np.sin( t ) for t in np.radians( np.arange( 1., 90., 2. ) )
              if core._pesc( np.asarray( t ), core.attn.Delta ) > 0.5 )
    w2 = sum( np.sin( t ) for t in np.radians( np.arange( 1., 90., 2. ) ) ) - w1
    type1, type2 = avg[ True ] / w1, avg[ False ] / w2
    ratio = type1 / type2
    assert 5. < ratio[0] < 20.
    assert 1.1 < ratio[1] < 2.


def test_panchromatic_polar_dust_feeds_warm_dust () :

    """The energy absorbed by the polar dust is re-emitted by warm dust: the
    near-IR hot dust does not change with E(B-V), the mid-IR does."""

    ll = np.array( [ 2.e+4, 2.3e+5 ] )
    core = Panchromatic( ll, do_Xray = False, theta_view = np.radians( 39. ) )
    clear = ( core( ll, EBV = 0. ), core.components['dust_obs'].copy() )[1]
    red = ( core( ll, EBV = 1. ), core.components['dust_obs'].copy() )[1]
    assert red[0] / clear[0] == pytest.approx( 1., abs = 0.01 )
    assert red[1] / clear[1] > 2.


def test_panchromatic_hot_dust_temperature () :

    """TH sets the near-IR hot dust, not the mid- and far-IR."""

    ll = np.array( [ 1.e+4, 2.3e+5, 2.e+6 ] )
    core = Panchromatic( ll, do_Xray = False, theta_view = np.radians( 33. ) )
    dust = { TH : ( core( ll, TH = TH ), core.components['dust_obs'].copy() )[1]
             for TH in ( 800., 1000., 1500., 2000. ) }
    assert dust[1500.][0] > 10. * dust[1000.][0]
    for TH in ( 800., 1500., 2000. ) :
        assert np.abs( np.log10( dust[TH][1:] / dust[1000.][1:] ) ).max() < 0.02


def test_panchromatic_invalid_options () :

    """Options outside their physical range are rejected."""

    for kwargs in ( { 'fsc' : 1. }, { 'N0' : 1. }, { 'fhot' : 1.5 },
                    { 'tau_hot' : -1. }, { 'eps_warm' : 0. },
                    { 'sil_abs' : 0.1 }, { 'sil_abs' : -np.inf },
                    { 'sil_ret' : -0.1 }, { 'sil_ret' : 1.1 } ) :
        with pytest.raises( ValueError ) :
            Panchromatic( _LGRID, do_Xray = False, **kwargs )
    with pytest.raises( RuntimeError ) :
        Panchromatic( _LGRID, do_Xray = False, TH = 0. )


def test_panchromatic_isotropic_warm_dust () :

    """Without hot dust, with eps_warm = inf and without silicate absorption
    the dust emission is isotropic and has the shape of the warm-dust
    template, normalised to the luminosity absorbed by the torus and the
    polar dust."""

    ll = np.logspace( 3, 8, 300 )
    core = Panchromatic( ll, do_Xray = False, fhot = 0., eps_warm = np.inf, sil_abs = 0. )
    dust = [ ( core( ll, theta_view = t ), core.components['dust_obs'].copy() )[1]
             for t in ( 0.1, 1.5 ) ]
    expected = core.disk.Lbol * ( 1. - core.fsc ) * ( 1. - core._f1 * core._Tavg ) * core.dust.warm( ll )
    for d in dust :
        np.testing.assert_allclose( d, expected, rtol = 1.e-12 )


@pytest.mark.parametrize( 'opts', [ {}, { 'N0' : None }, { 'sil_ret' : 1. }, { 'sil_ret' : 0. } ] )
def test_panchromatic_cache ( opts ) :

    """Any sequence of parameter changes, through set_parameters or the call,
    on alternating wavelength grids, gives the emission of a model built from
    scratch with the same parameters."""

    rng = np.random.default_rng( 1 )
    grids = ( _LGRID, np.logspace( -2, 11, 777 ) )
    bounds = { 'Lbol' : ( 9., 13. ), 'theta_view' : ( 0., 0.5 * np.pi ),
               'delta' : ( -1., 1. ), 'TH' : ( 800., 2000. ), 'Delta' : ( 0., 0.5 * np.pi ),
               'EBV' : ( 0., 1. ), 'RL' : ( 1.e+2, 1.e+6 ) }
    core = Panchromatic( grids[0], **opts )
    params = dict( core.params )
    for step in range( 40 ) :
        keys = rng.choice( list( bounds ), size = rng.integers( 1, 4 ), replace = False )
        new = { k : rng.uniform( *bounds[k] ) for k in keys }
        if 'Lbol' in new :
            new['Lbol'] = 10.**new['Lbol']
        params.update( new )
        ll = grids[ ( step // 4 ) % 2 ]
        if rng.integers( 2 ) :
            core.set_parameters( **new )
            core( ll )
        else :
            core( ll, **new )
        ref = Panchromatic( ll, **opts, **params )
        ref( ll )
        for key in ( 'disk_int', 'disk_obs', 'dust_obs', 'jets_obs', 'xray_obs' ) :
            np.testing.assert_allclose( core.components[key], ref.components[key],
                                        rtol = 1.e-10, atol = 0. )


def test_panchromatic_delta_changes_disk () :

    """delta changes the slope of the disk between 1250 and 5e4 Angstrom."""

    core = Panchromatic( _LGRID, do_Xray = False )
    ll = np.array( [ 1500., 4000. ] )
    before = core.disk.iso( ll )
    core.set_parameters( delta = 0.5 )
    after = core.disk.iso( ll )
    assert after[1] / after[0] > 1.5 * before[1] / before[0]


def test_panchromatic_polar_dust_extinction () :

    """A_lambda / E(B-V) of the SMC is R_V = 2.74 at V and positive in the
    near-IR."""

    core = Panchromatic( _LGRID, do_Xray = False, EBV = 1. )
    T = core.attn._Av( np.array( [ 5291., 2.2e+4 ] ) )
    assert T[0] == pytest.approx( 10.**( -0.4 * 2.74 ), rel = 1.e-6 )
    assert 0. < T[1] < 0.9


@pytest.mark.parametrize( 'kwargs', [
    { 'theta_view' : 1.546 }, { 'theta_view' : 1.546, 'TH' : 2000. },
    { 'Delta' : 0.5 * np.pi }, { 'EBV' : 1. },
] )
def test_panchromatic_no_steps ( kwargs ) :

    """No steps in lambda L_lambda between 0.1 and 1e11 Angstrom, where it is
    within 6 dex of its maximum."""

    ll = np.logspace( -1, 11, 40000 )
    y = np.log10( Panchromatic( ll, Lbol = _LBOL_LSOL, **kwargs )( ll ) * ll )
    visible = y[1:-1] > y.max() - 6.
    assert np.abs( np.diff( y, 2 ) )[visible].max() < 0.005


def test_panchromatic_torus_edge_is_continuous () :

    """With the soft torus edge the observed disk changes continuously with
    the viewing angle across pi/2 - Delta."""

    core = Panchromatic( _LGRID, do_Xray = False, Delta = np.radians( 40. ) )
    i3000 = np.argmin( np.abs( _LGRID - 3000. ) )
    theta = np.radians( np.linspace( 45., 55., 101 ) )
    disk = np.array( [ ( core( _LGRID, theta_view = t ), core.components['disk_obs'][i3000] )[1]
                       for t in theta ] )
    assert np.abs( np.diff( np.log10( disk ) ) ).max() < 0.05


def test_panchromatic_disk_and_dust_grid_independent () :

    """Disk and dust do not depend on the wavelength grid of the caller."""

    fine = np.logspace( -3, 12, 20000 )
    coarse = np.r_[ 1., np.logspace( 1.66, 10., 300 ) ]
    f = Panchromatic( fine, do_Xray = False ); f( fine )
    c = Panchromatic( coarse, do_Xray = False ); c( coarse )
    for key in ( 'disk_int', 'disk_obs', 'dust_obs' ) :
        y = np.interp( np.log( coarse ), np.log( fine ), f.components[key] )
        visible = c.components[key] > 1.e-6 * c.components[key].max()
        np.testing.assert_allclose( c.components[key][visible], y[visible], rtol = 2.e-3 )


def test_gxy_dump_load_keeps_agn_options () :

    """The options of the AGN model are stored by GXY.dump, so that a model
    rebuilt with GXY.load has the same physics and emission."""

    from galapy.Galaxy import GXY
    opts = dict( fsc = 0., N0 = None, fhot = 0., tau_hot = 1., eps_warm = np.inf, sil_abs = -0.5,
                 sil_ret = 0.3 )
    gxy = GXY( do_AGN = True, agn = { 'model' : 'Panchromatic', 'theta_view' : 1.2, **opts } )
    new = GXY.load( gxy.dump() )
    assert new.agn.options == opts
    assert new.agn.params == gxy.agn.params
    np.testing.assert_array_equal( new.components['AGN'], gxy.components['AGN'] )


def test_fritz_template_nested_parameters_and_dump () :

    """Template parameters passed as a nested 'template' dictionary, the form
    built from 'agn.template.*' keys, select the template; GXY.dump and
    GXY.load keep it."""

    from galapy.Galaxy import GXY
    expected = { 'ct' : 60, 'al' : 0., 'be' : -0.5, 'ta' : 1., 'rm' : 60, 'ia' : 89.99 }
    gxy = GXY( do_AGN = True, agn = { 'model' : 'Fritz2006', 'fAGN' : 0.1 } )
    gxy.set_parameters( agn = { 'template' : { 'ct' : 60, 'ta' : 1., 'ia' : 89.99 } } )
    assert gxy.agn.core.params['template'] == expected
    assert gxy.params['agn']['template'] == expected
    new = GXY.load( gxy.dump() )
    assert new.agn.core.params['template'] == expected
    assert new.params['agn']['fAGN'] == 0.1
    np.testing.assert_array_equal( new.components['AGN'], gxy.components['AGN'] )


@pytest.mark.parametrize( 'kwargs', [ {}, { 'N0' : None }, { 'eps_warm' : np.inf } ] )
def test_panchromatic_silicate_redistributes_over_directions ( kwargs ) :

    """With sil_ret = 1 the silicate absorption only moves the warm torus
    emission between directions: at every wavelength the dust emission
    averaged over the sphere does not depend on sil_abs (independent
    quadrature in theta)."""

    trapz = getattr( np, 'trapezoid', None ) or np.trapz
    ll = np.logspace( 4, 6.5, 200 )
    theta = np.linspace( 0., 0.5 * np.pi, 4001 )
    avg = []
    for sil_abs in ( 0., -0.35, -2. ) :
        core = Panchromatic( ll, do_Xray = False, sil_abs = sil_abs, sil_ret = 1., **kwargs )
        dust = np.array( [ ( core( ll, theta_view = t ), core.components['dust_obs'].copy() )[1]
                           for t in theta ] )
        avg.append( trapz( dust * np.sin( theta )[ :, None ], theta, axis = 0 ) )
    np.testing.assert_allclose( avg[1], avg[0], rtol = 2.e-3 )
    np.testing.assert_allclose( avg[2], avg[0], rtol = 2.e-3 )


def test_panchromatic_silicate_emission_and_absorption () :

    """With silicate absorption, all of it re-emitted in the bands, the
    10 micron band is in emission when the inner torus is seen directly and
    in absorption through the torus, while the near-IR is unchanged."""

    ll = np.logspace( 4, 6, 400 )
    i10 = np.argmin( np.abs( ll - 9.865e+4 ) )
    for theta, sign in ( ( 0.1, +1. ), ( 1.5, -1. ) ) :
        ref = Panchromatic( ll, do_Xray = False, sil_abs = 0., sil_ret = 1. )
        ref( ll, theta_view = theta )
        sil = Panchromatic( ll, do_Xray = False, sil_abs = -0.35, sil_ret = 1. )
        sil( ll, theta_view = theta )
        r = sil.components['dust_obs'] / ref.components['dust_obs']
        assert sign * np.log( r[i10] ) > 0.01
        assert np.abs( np.log( r[ ll < 3.e+4 ] ) ).max() < 1.e-4


def test_panchromatic_hot_dust_midir_extinction () :

    """Beyond 3e4 Angstrom the torus optical depth to the hot dust follows
    the mid-IR curve of Gordon et al. (2021), silicate bands included."""

    from galapy.AGN_core.Panchromatic import k_gor21
    ll = np.logspace( 3.5, 6, 500 )
    core = Panchromatic( ll, do_Xray = False )
    core( ll )
    lh = ll[ core._wh ]
    for lam in ( 6.e+4, 9.865e+4, 1.8e+5 ) :
        i = np.argmin( np.abs( lh - lam ) )
        assert core._kh[i] == pytest.approx( k_gor21( lh[i] ) / k_gor21( 2.e+4 ), rel = 1.e-3 )
    i10 = np.argmin( np.abs( lh - 9.865e+4 ) )
    assert core._kh[i10] > 2. * core._kh[ np.argmin( np.abs( lh - 7.e+4 ) ) ]


def test_panchromatic_silicate_energy_to_warm_continuum () :

    """With sil_ret = 0 the band light absorbed through the torus is re-emitted
    by the warm dust: seen face-on, the extra emission has the shape of the
    warm-dust template, without bands, while through the torus the 10 micron
    band deepens with |sil_abs|."""

    ll = np.logspace( 4, 6, 400 )
    w = ( ll > 3.e+4 ) & ( ll < 3.e+5 )
    i10 = np.argmin( np.abs( ll - 9.865e+4 ) )
    ref = Panchromatic( ll, do_Xray = False, sil_abs = 0., sil_ret = 0. )
    ref( ll, theta_view = 0. )
    sil = Panchromatic( ll, do_Xray = False, sil_abs = -1., sil_ret = 0. )
    sil( ll, theta_view = 0. )
    extra = ( sil.components['dust_obs'] - ref.components['dust_obs'] ) / sil.dust.warm( ll )
    assert extra[w].min() > 0.
    np.testing.assert_allclose( extra[w], extra[w].mean(), rtol = 1.e-3 )
    depth = []
    for sil_abs in ( 0., -0.5, -1., -2. ) :
        core = Panchromatic( ll, do_Xray = False, sil_abs = sil_abs, sil_ret = 0. )
        core( ll, theta_view = 1.5 )
        depth.append( core.components['dust_obs'][i10] / core.dust.warm( ll )[i10] )
    assert np.all( np.diff( depth ) < 0. )


def test_panchromatic_silicate_bands_tapered () :

    """The silicate bands of the Gordon et al. (2021) curve are tapered
    smoothly beyond the range of its fit, 3.8e5 Angstrom: unchanged at 3e5,
    halved at 4.5e5 Angstrom."""

    from galapy.AGN_core.Panchromatic import k_gor21, silicate_profile
    assert silicate_profile( 9.865e+4 ) == pytest.approx( 1., rel = 1.e-5 )
    from galapy.AGN_core.Panchromatic import _modified_drude
    bands = lambda lmu : ( 0.06893 * _modified_drude( lmu, 9.865, 2.507, -0.232 ) +
                           0.02684 * _modified_drude( lmu, 19.973, 16.989, -0.273 ) )
    assert silicate_profile( 3.e+5 ) == pytest.approx( bands( 30. ) / bands( 9.865 ), rel = 1.e-2 )
    assert silicate_profile( 4.5e+5 ) == pytest.approx( 0.5 * bands( 45. ) / bands( 9.865 ), rel = 1.e-3 )
    assert silicate_profile( 1.e+6 ) < 1.e-6
    ll = np.logspace( 4.5, 6.5, 50 )
    np.testing.assert_allclose( k_gor21( ll ), k_gor21( ll, bands = False ) + k_gor21( ll, continuum = False ),
                                rtol = 1.e-12 )


@pytest.mark.parametrize( 'theta', [ 0.1, 1.5 ] )
def test_panchromatic_cache_delta_at_fixed_view ( theta ) :

    """With a sharp torus edge, a change of Delta that leaves the direct view
    of the disk unchanged (P = 1 or 0) still updates the dust emission."""

    ll = np.logspace( 3, 7, 300 )
    core = Panchromatic( ll, do_Xray = False, N0 = None, theta_view = theta, Delta = 0.5 )
    core( ll )
    core( ll, Delta = 0.7 )
    ref = Panchromatic( ll, do_Xray = False, N0 = None, theta_view = theta, Delta = 0.7 )
    ref( ll )
    np.testing.assert_allclose( core.components['dust_obs'], ref.components['dust_obs'],
                                rtol = 1.e-12, atol = 0. )
