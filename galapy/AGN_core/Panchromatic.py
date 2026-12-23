#######################################################################################
# External imports

import numpy
from scipy.special import expit, ndtr
from scipy.constants import h,c,k
# [hc/k] = Ang * K
hc_k = 1.e+10 * h * c / k
# smallest log-value representable (log of the smallest positive double)
_LOGTINY = numpy.log( numpy.finfo( float ).tiny )
# internal wavelength grid [Angstrom] on which templates and integrals are built
_LGRID = numpy.logspace( -3., 12., 2001 )

#######################################################################################
# Internal imports

from galapy.internal.utils import trap_int
from galapy.internal.interp import lin_interp
from galapy.internal.constants import clight, Ang_to_keV

#######################################################################################
# Support functions

# Smooth steps with the same central slope as expit(k*x), but Gaussian tails:
# they vanish faster than any power law, so no truncation is needed.
_c_step = numpy.sqrt( numpy.pi / 8. )
def sigmoid ( x, k ) :
    """Smooth step rising around x = 0 with central slope k/4"""
    return ndtr( _c_step * k * x )
def inv_sigmoid ( x, k ) :
    """Smooth step falling around x = 0 with central slope -k/4"""
    return ndtr( -_c_step * k * x )
def safe_exp(x):
    """
    Compute a numerically stable exponential using the logistic sigmoid (expit).

    Parameters
    ----------
    x : array_like
        Input value or array.

    Returns
    -------
    out : ndarray or scalar
        The exponential of `x`, computed safely without overflow.
    """
    x = numpy.asarray(x)
    
    # exp(x) = sigmoid(x) / sigmoid(-x)
    # where sigmoid(x) = expit(x) is numerically stable
    # To avoid division by zero, we add a very small epsilon
    eps = numpy.finfo(x.dtype).tiny if numpy.issubdtype(x.dtype, numpy.floating) else 1e-300
    # (alternatively we can fix the small epsilon to the following minimum
    # but the above expression costs only 5 micro-sec)
    # eps = 1.e-300 
    sigma_pos = expit(x)
    sigma_neg = 1.0 - sigma_pos  # equivalent to expit(-x) but cheaper and stable
    
    return sigma_pos / numpy.maximum(sigma_neg, eps)

#######################################################################################
# A generic class implementing a normalized piecewise power-law 

class piecewise_powerlaw () :
    
    def __init__ ( self, lgrid, 
                   expnt = [1.2, 0.8, -0.5, -3.0], 
                   bound = [12.5, 500., 1250., 5.e+4, numpy.inf],
                   sigma = .3
                 ) :
        self.lgrid  = lgrid
        self.smooth = 1./sigma
        self.llgrid = numpy.log(lgrid, dtype=float)
        self.lbound = numpy.log(bound, dtype=float)
        self.expnt  = numpy.array(expnt, dtype=float)
        
        # compute weights
        self.weight = numpy.array([
            sigmoid( self.llgrid - self.lbound[i], self.smooth ) *
            inv_sigmoid( self.llgrid - self.lbound[i+1], self.smooth )
            for i in range(self.lbound.size-1) 
        ])
        
        self._set_expnt( self.expnt )

    def _set_expnt ( self, expnt ) :
        """(Re-)compute the normalized emission for the exponents ``expnt``"""
        expnt = numpy.array(expnt, dtype=float)
        # windowed power laws, recomputed only for the exponents that change
        if not hasattr( self, '_base' ) :
            self._base = numpy.exp( expnt[:,numpy.newaxis] * self.llgrid ) * self.weight
        else :
            for ii in numpy.flatnonzero( expnt != self.expnt ) :
                self._base[ii] = numpy.exp( expnt[ii] * self.llgrid ) * self.weight[ii]
        self.expnt = expnt
        # compute coefficients (continuity at the bounds)
        self.coeff = numpy.zeros_like(self.expnt)
        for ii in range(self.expnt.size-2, -1, -1) :
            self.coeff[ii] = (
                self.coeff[ii+1] +
                (self.expnt[ii+1]-self.expnt[ii]) *
                self.lbound[ii+1]
            )
            
        # compute emission
        self._emission = numpy.exp( self.coeff ) @ self._base
        
        # normalize emission
        # the integral is in ln(lambda) because we consider nu*L(nu) -> L(lambda)/lambda
        self.norm = trap_int(self.llgrid, self._emission)
        self._emission /= self.norm
        
#######################################################################################
# Support functions

def get_view_fact ( theta ) :
    costheta = numpy.cos(theta)
    return 6./7. * costheta * ( 1 + 2 * costheta )
        
#######################################################################################
# Mid-IR extinction and silicate features: average diffuse Milky Way curve of
# Gordon et al. (2021, Tables 5-6), continuum B lambda^-alpha plus modified
# Drude profiles of the 10 and 20 micron silicate bands (lambda in micron in
# the fit)

def _modified_drude ( lmu, l0, g0, a ) :
    g = 2. * g0 / ( 1. + numpy.exp( a * ( lmu - l0 ) ) )
    return ( g / l0 )**2 / ( ( lmu / l0 - l0 / lmu )**2 + ( g / l0 )**2 )

def k_gor21 ( ll, continuum = True, bands = True ) :
    """A_lambda / A_V of Gordon et al. (2021) at the wavelengths ll [Angstrom]:
    power-law continuum and silicate bands. The bands are tapered smoothly
    around the long end of the range of the fit, 3.8e5 Angstrom (by 6% at
    3.5e5, to one half at 4.5e5 Angstrom)."""
    lmu = numpy.asarray( ll, dtype = float ) * 1.e-4
    out = numpy.zeros_like( lmu )
    if bands :
        out = out + ( 0.06893 * _modified_drude( lmu, 9.865, 2.507, -0.232 ) +
                      0.02684 * _modified_drude( lmu, 19.973, 16.989, -0.273 ) ) * \
            inv_sigmoid( numpy.log( lmu / 45. ), 10. )
    if continuum :
        out = out + 0.366 * lmu**-1.480
    return out

def silicate_profile ( ll ) :
    """Shape of the 10 and 20 micron silicate bands, unity at 9.865e4 Angstrom"""
    return k_gor21( ll, continuum = False ) / k_gor21( 9.865e+4, continuum = False )

def _k_hot ( ll, smc, bands = True ) :
    """Optical depth of the torus to the hot-dust emission, in units of its
    value at 2e4 Angstrom: extinction curve of the polar dust (SMC) in the
    near-IR (smc: its A_lambda / E(B-V)), joined around 3e4 Angstrom to the
    mid-IR curve of Gordon et al. (2021), with or without the silicate bands"""
    ll = numpy.asarray( ll, dtype = float )
    wj = sigmoid( numpy.log( ll / 3.e+4 ), 10. )
    return ( ( 1. - wj ) * smc( ll ) / smc( 2.e+4 ) +
             wj * k_gor21( ll, bands = bands ) / k_gor21( 2.e+4 ) )

#######################################################################################
# Disk emission

class agn_disk ( piecewise_powerlaw ) :
    
    def __init__ (
            self, *args,
            Lbol = 1.e+11, theta_view = 0.576, delta = -0.36,
            **kwargs ) :
        kwargs.update(
            expnt = [1.2, 0.8, -0.5+delta, -3.0],
            bound = [12.5, 500., 1250., 5.e+4, numpy.inf]
        )
        super().__init__(*args, **kwargs)
        self._set_log()
        self.delta = delta
        # set free parameters
        _ = self.set_params( Lbol = Lbol, theta_view = theta_view )

    def _set_log ( self ) :
        log_pw = numpy.full_like(self._emission, _LOGTINY)
        # safe log:
        numpy.log(
            self._emission, out = log_pw,
            where=(self._emission>0.0)
        )
        # interpolator:
        self._fcall = lin_interp(
            self.llgrid,
            log_pw
        )

    def set_params ( self, Lbol = None, theta_view = None, delta = None ) :
        changed = False
        if Lbol is not None :
            self.Lbol = Lbol
            changed |= True
        if theta_view is not None :
            self.theta_view = theta_view
            self.view_fact = get_view_fact( self.theta_view )
            changed |= True
        if delta is not None and delta != self.delta :
            self.delta = delta
            self._set_expnt( [1.2, 0.8, -0.5+delta, -3.0] )
            self._set_log()
            changed |= True
        return changed

    def iso ( self, ll ) :
        """Isotropic-equivalent disk emission (Lbol * normalized shape)"""
        ret1 = self._fcall(numpy.log(ll))
        # return zero values when the function is not defined:
        return self.Lbol * numpy.where(
            ret1>_LOGTINY, numpy.exp(ret1), 0.
        )

    def __call__ ( self, ll, **kwargs ) :
        _ = self.set_params(**kwargs)
        return self.view_fact * self.iso( ll )

#######################################################################################
# AGN attenuation

_f37 = 0.42857142857142855
_f47 = 0.57142857142857140

class agn_attenuation () :

    # A_lambda/E(B-V) of the SMC: Prevot et al. (1984) E(lambda-V)/E(B-V) at
    # 1275-5291 Angstrom plus R_V = 2.74 (Gordon et al. 2003). Below 1275
    # Angstrom a smooth roll-over to the constant 24, of the order of the values
    # of SMC dust models between 700 and 1000 Angstrom
    # ( [ (17.27 (lambda/1275)^-1.3)^-4 + 24^-4 ]^-1/4 ); above 5291 Angstrom
    # the SMC dust-model curve used by CIGALE (Yang et al. 2022), rescaled to
    # match at 5291 Angstrom.
    ll_pr84 = numpy.log10([
          10., 320., 359., 403., 452., 508., 570., 639., 717., 804., 903.,1013.,1136.,
        1275.,1330.,1385.,1435.,1490.,1545.,1595.,
        1647.,1700.,1755.,1810.,1860.,1910.,2000.,
        2115.,2220.,2335.,2445.,2550.,2665.,2778.,
        2890.,2995.,3105.,3704.,4255.,5291.,
        6000.,7000.,9000.,1.25e+4,1.65e+4,2.2e+4,3.5e+4,5.e+4
    ])
    AV_pr84 = numpy.r_[
        [ 23.98, 23.98, 23.97, 23.94, 23.90, 23.82, 23.67, 23.42, 23.00, 22.31,
          21.28, 19.88, 18.17 ],
        2.74 + numpy.array([
        13.54,12.52,11.51,10.80, 9.84, 9.28, 9.06, 
         8.49, 8.01, 7.71, 7.17, 6.90, 6.76, 6.38,
         5.85, 5.30, 4.53, 4.24, 3.91, 3.49, 3.15, 
         3.00, 2.65, 2.29, 1.67, 1.00, 0.00 ]),
        [ 2.299,1.820,1.213,0.705,0.464,0.308,0.153,0.088 ]
    ]
    
    def __init__ ( self, Delta = 0.7, EBV = 0.02 ) :
        self._fSMC_pr84 = lin_interp(
            type(self).ll_pr84, type(self).AV_pr84
        )
        _ = self.set_params( Delta = Delta, EBV = EBV )

    def set_params ( self, Delta = None, EBV = None ) :
        changed = False
        if Delta is not None :
            self.Delta = Delta
            sinD = numpy.sin( self.Delta )
            # fraction of the disk luminosity escaping a torus with a sharp edge
            self.fact_trigonometric1 = _f47 + _f37 * numpy.cos(self.Delta)**2 - _f47 * sinD*sinD*sinD
            changed |= True
        if EBV is not None :
            self.EBV = EBV
            changed |= True
        return changed

    def __str__ ( self ) :
        return f'{type(self).__name__}(Delta = {self.Delta:.4f}, EBV = {self.EBV:.4f})'

    def __repr__ ( self ) :
        return f'{type(self).__name__}(Delta = {self.Delta}, EBV = {self.EBV})'

    def curve ( self, ll ) :
        """A_lambda / E(B-V) at the wavelengths ll [Angstrom]"""
        return numpy.maximum(
            self._fSMC_pr84( numpy.log(ll)*0.43429448190325176 ), 0. )

    def _Av ( self, ll ) :
        """Transmission of the polar dust screen"""
        return 10**( -0.4 * self.EBV * self.curve( ll ) )


#######################################################################################
# AGN dust emission: torus + polar

class agn_dust () :
    """Dust emission templates, lambda * L_lambda with unit integral over ln(lambda).

    - warm dust: piecewise power law with exponents expnt[:-1] between the
      bounds. Beyond bound[-2] it decreases as the Rayleigh-Jeans tail of a
      modified black body with emissivity index beta = -1 - expnt[-1]
      (beta = 1.5 by default, Mullaney et al. 2011),
      lambda * L_lambda ~ lambda**(expnt[-1] - 2);
    - hot dust: black body of temperature TH,
      lambda * L_lambda ~ lambda**-4 / ( exp(hc / lambda k TH) - 1 ),
      switched off beyond bound[-2], where the far-IR tail of the warm dust
      starts.

    Called, it returns the angle-averaged torus emission, in which the hot
    dust carries the fraction fhot of the luminosity.
    """
    
    def __init__ ( self, lgrid, TH = 900., fhot = 0.45,
                   expnt = [0.8, -0.8, -2.5],
                   bound = [5.e+4, 2.e+5, 4.e+5, numpy.inf],
                   **kwargs ) :

        # set lambda grid
        self.lgrid = lgrid # shallow copy
        self.fhot = fhot
        
        # warm dust: piecewise power-law
        _pw = piecewise_powerlaw(
            self.lgrid, expnt = list(expnt[:-1]) + [expnt[-1]-2.], bound = bound, **kwargs
        )
        _logpw = numpy.full_like( _pw._emission, _LOGTINY )
        # safe log
        numpy.log(
            _pw._emission, out = _logpw, where = ( _pw._emission > 0.0 )
        )
        self._pw_fcall = lin_interp( _pw.llgrid, _logpw )

        # hot dust: black body switched off at bound[-2]
        self.smooth = _pw.smooth
        self._llb = _pw.lbound[-2]
        _w = inv_sigmoid( _pw.llgrid - self._llb, self.smooth )
        # the hot-dust term is negligible where its window is below 1e-12
        _wh = _w > 1.e-12
        self._llgrid, self._w_h = _pw.llgrid[_wh], _w[_wh]
        self._l4_h, self._x0_h = self.lgrid[_wh]**-4, hc_k / self.lgrid[_wh]
        _ = self.set_params(TH)
        
    def set_params ( self, TH = None ) :
        changed = False
        if TH is not None :
            if not TH > 0. :
                raise RuntimeError( 'The hot-dust temperature TH must be positive.' )
            self.TH = TH
            # normalisation of the hot dust to unit integral over ln(lambda)
            _int = trap_int( self._llgrid, self._bbx( self._l4_h, self._x0_h ) * self._w_h )
            if not ( numpy.isfinite( _int ) and _int > 0. ) :
                raise RuntimeError( f'Cannot normalise the hot dust for TH = {TH}.' )
            self._bbn = 1. / _int
            changed |= True
        return changed
            
    def _bbx ( self, l4, x0 ) :
        """lambda L_lambda of a black body of temperature TH (arbitrary units),
        from l4 = lambda**-4 and x0 = hc / lambda k [K]"""
        x = x0 / self.TH
        return l4 * numpy.exp( -x ) / -numpy.expm1( -x )

    def _bb ( self, ll ) :
        return self._bbx( ll**-4, hc_k / ll )

    def warm ( self, ll ) :
        """Warm-dust template"""
        return numpy.exp( self._pw_fcall( numpy.log( ll ) ) )

    def hot ( self, ll ) :
        """Hot-dust template"""
        return self._bbn * self._bb( ll ) * inv_sigmoid( numpy.log( ll ) - self._llb, self.smooth )
            
    def __call__ ( self, ll, **kwargs ) :
        _ = self.set_params(**kwargs)
        return ( 1. - self.fhot ) * self.warm( ll ) + self.fhot * self.hot( ll )

#######################################################################################
# Radio Jets

class agn_jets () :
    r"""Radio jets: a Doppler-boosted flat-spectrum core and isotropic
    steep-spectrum lobes.

    The emission towards ``theta_view`` is

    .. math::

       \lambda L_\lambda(\nu) = N \left[ \delta^{2+\alpha_f}
       \frac{S(\nu; \alpha_f, \delta\nu_{b,c}, \delta\nu_{c,c})}{S(5\,\mathrm{GHz}; \alpha_f, \nu_{b,c}, \nu_{c,c})}
       + R_\mathrm{ext} \frac{S(\nu; \alpha_s, \nu_{b,l}, \nu_{c,l})}{S(5\,\mathrm{GHz}; \alpha_s, \nu_{b,l}, \nu_{c,l})} \right]

    with :math:`S(\nu; \alpha, \nu_b, \nu_c) = (\nu / 5\,\mathrm{GHz})^{1-\alpha}
    (1 + \nu/\nu_b)^{-1/2} \exp(-\nu/\nu_c)` and Doppler factor
    :math:`\delta = [\Gamma - (\Gamma^2-1)^{1/2} \cos\theta]^{-1}`. The break
    and cut-off of the core are given in the jet frame and shifted by
    :math:`\delta`, so that the core spectrum is shifted as a whole. The core
    has unit intrinsic luminosity at 5 GHz, so ``Rext`` is the ratio of the
    lobe luminosity to the intrinsic core luminosity at 5 GHz. ``N`` makes
    the 5 GHz emission towards ``theta_view`` equal to
    RL L_nu(2500 Angstrom), with L_nu(2500 Angstrom) the intrinsic disk
    luminosity seen at 30 degrees.

    Parameters
    ----------
    RL : float
        Radio loudness, L_nu(5 GHz) towards ``theta_view`` over the intrinsic
        L_nu(2500 Angstrom) of the disk seen at 30 degrees.
    theta_view : float
        Angle between the line of sight and the jet axis [rad].
    LAD2500 : float
        Isotropic-equivalent lambda L_lambda of the intrinsic disk at
        2500 Angstrom.
    """

    # spectral indices of the core and of the lobes, L_nu ~ nu^-alpha
    aflat = 0.1
    asteep = 0.8

    # bulk Lorentz factor of the core and lobe-to-core luminosity ratio at 5 GHz
    glorentz = 10.
    Rext = 10.

    # break and cut-off frequencies [Hz]: core in the jet frame, lobes
    nub_core = 1.e+10
    nuc_core = 1.5e+12
    nub_lobe = 2.e+10
    nuc_lobe = 1.e+12

    def __init__ ( self, RL = 1.e+4, theta_view = 0.576, LAD2500 = 1.e+44 ) :
        cls = type( self )
        self._view_fact30 = get_view_fact( numpy.radians( 30.0 ) )
        self._glorentz2 = numpy.sqrt( cls.glorentz * cls.glorentz - 1. )
        self._S5core = self._shape( 5.e+9, cls.aflat, cls.nub_core, cls.nuc_core )
        self._S5lobe = self._shape( 5.e+9, cls.asteep, cls.nub_lobe, cls.nuc_lobe )
        _ = self.set_params( RL = RL, theta_view = theta_view, LAD2500 = LAD2500 )

    @staticmethod
    def _shape ( nu, alpha, nub, nuc ) :
        """nu L_nu of a power law with index alpha, a break at nub that
        steepens it by 1/2 and an exponential cut-off at nuc, unity at 5 GHz
        without break and cut-off"""
        return ( nu / 5.e+9 )**( 1. - alpha ) / numpy.sqrt( 1. + nu / nub ) * numpy.exp( -nu / nuc )

    def doppler ( self, theta_view ) :
        """Doppler factor of the core seen at ``theta_view`` [rad]"""
        return 1. / ( type( self ).glorentz - self._glorentz2 * numpy.cos( theta_view ) )

    def core ( self, nu, powerlaw = None ) :
        """lambda L_lambda of the core towards theta_view, in units of its
        intrinsic luminosity at 5 GHz, at frequencies ``nu`` [Hz].
        ``powerlaw``, if given, is (nu / 5 GHz)^(1 - aflat) on the same
        frequencies."""
        if powerlaw is None :
            powerlaw = ( nu / 5.e+9 )**( 1. - type( self ).aflat )
        return ( self.boost / self._S5core * powerlaw /
                 numpy.sqrt( 1. + nu / self._nub ) * numpy.exp( -nu / self._nuc ) )

    def lobes ( self, nu ) :
        """lambda L_lambda of the lobes, in units of the intrinsic core
        luminosity at 5 GHz, at frequencies ``nu`` [Hz]"""
        cls = type( self )
        return cls.Rext * self._shape( nu, cls.asteep, cls.nub_lobe, cls.nuc_lobe ) / self._S5lobe

    def set_params ( self, RL = None, theta_view = None, LAD2500 = None ) :
        changed = False
        cls = type( self )
        if RL is not None :
            self.RL = RL
            changed |= True
        if theta_view is not None :
            self.theta_view = theta_view
            d = self.doppler( theta_view )
            self.boost = d**( 2. + cls.aflat )
            self._nub, self._nuc = d * cls.nub_core, d * cls.nuc_core
            self._L5 = self.core( 5.e+9 ) + cls.Rext
            changed |= True
        if LAD2500 is not None :
            self.LAD2500 = LAD2500 * self._view_fact30
            changed |= True
        self.norm = self.RL * self.LAD2500 * ( 2500. * 5.e+9 / clight['A/s'] ) / self._L5
        return changed

    def __call__ ( self, ll, **kwargs ) :
        _ = self.set_params( **kwargs )
        nu = clight['A/s'] / numpy.asarray( ll, dtype = float )
        return self.norm * ( self.core( nu ) + self.lobes( nu ) )

#######################################################################################
# AGN X-ray corona

class agn_xray () :
    """X-ray corona of the accretion disk.

    A power law with photon index ``gamma`` and an exponential cut-off at
    ``Ecut`` [keV], which declines smoothly towards wavelengths longer than
    ``lcut`` [Angstrom]:

        lambda L_lambda = Lbol / K_X(Lbol) * N * E^(2 - gamma) * exp(-E / Ecut)
                          * Phi[ log10(lcut / lambda) / swidth ]

    with Phi the standard normal cumulative distribution and ``swidth`` the
    width of the decline [dex]. N normalises the luminosity between 1.24 and
    6.2 Angstrom [2-10 keV] to Lbol / K_X(Lbol), computed once on a grid of
    its own: the corona is analytic and does not depend on the grid it is
    evaluated on.

    Parameters
    ----------
    Lbol : float
        Bolometric luminosity of the accretion disk [Lsun].
    norm : str
        Normalisation: only ``'bolometric'``, the 2-10 keV bolometric
        correction K_X(Lbol) of Duras et al. (2020).
    """
    
    Ecut = 3.e+2
    gamma = 1.8
    lcut = 1.25e+2
    swidth = 0.3
    
    def __init__ ( self, Lbol = 1.e+11, norm = 'bolometric' ) :
        
        if norm != 'bolometric' :
            raise ValueError( "norm must be 'bolometric'." )
        self.norm = norm
        # luminosity of the un-normalised shape between 1.24 and 6.2 Angstrom
        # [10-2 keV]; Ang_to_keV( 1. ) is hc [keV Angstrom]
        hc = Ang_to_keV( 1. )
        lgn = numpy.linspace( numpy.log( hc / 10. ), numpy.log( hc / 2. ), 256 )
        self.N = 1. / trap_int( lgn, self.shape( numpy.exp( lgn ), normalised = False ) )
        _ = self.set_params( Lbol = Lbol )

    def shape ( self, ll, normalised = True ) :
        """lambda L_lambda per unit 2-10 keV luminosity at the wavelengths ll [Angstrom]"""
        ll = numpy.asarray( ll, dtype = float )
        El = Ang_to_keV( ll )
        ret = ( El**( 2. - type(self).gamma ) * safe_exp( -El / type(self).Ecut ) *
                ndtr( numpy.log10( type(self).lcut / ll ) / type(self).swidth ) )
        return self.N * ret if normalised else ret
        
    def get_normalization ( self ) :
        """Hard X-ray (2-10 keV) bolometric correction K_X = Lbol / L_X as a
        function of Lbol in solar units: Duras et al. (2020), Eq. 2, general
        sample (Table 1)"""
        return 10.96 * ( 1. + ( numpy.log10( self.Lbol ) / 11.93 )**17.79 )
           
    def set_params ( self, Lbol = None ) :
        if Lbol is not None :
            self.Lbol = Lbol
            self.Lnorm = self.Lbol / self.get_normalization()
            return True
        return False
    
    def __call__ ( self, ll, **kwargs ) :
        _ = self.set_params( **kwargs )
        return self.Lnorm * self.shape( ll )

#######################################################################################
# AGN components wrapping model

def agn_build_params ( **kwargs ) :
    """ Standard function for building the parameters dictionary of class Panchromatic()
    """

    return {
        'Lbol'       : kwargs.get('Lbol',       1.e+11),
        'theta_view' : kwargs.get('theta_view', 0.576 ),
        'delta'      : kwargs.get('delta',     -0.36  ),
        'TH'         : kwargs.get('TH',       900.    ),
        'Delta'      : kwargs.get('Delta',      0.7   ),
        'EBV'        : kwargs.get('EBV',         .02  ),
        'RL'         : kwargs.get('RL',         1.e+4 ),
    }

class Panchromatic () :
    """Panchromatic AGN model: accretion disk, torus and polar dust, radio jets
    and X-ray corona.

    Parameters
    ----------
    lgrid : array-like
        Wavelength grid [Angstrom].
    Lbol, theta_view, delta, TH, Delta, EBV, RL : float
        Free parameters (see ``agn_build_params``).
    do_Xray : bool
        Whether to build the X-ray corona.
    fsc : float
        Fraction of the disk light intercepted by the torus and the polar
        dust that is scattered isotropically instead of absorbed.
    N0 : float or None
        Mean number of clouds on an equatorial line of sight of the clumpy
        torus (Nenkova et al. 2008), which gives a soft torus edge.
        ``None`` gives a sharp edge at theta_view = pi/2 - Delta.
    fhot : float
        Fraction of the torus re-emission carried by the hot dust.
    tau_hot : float
        Optical depth of the torus at 2e4 Angstrom to the hot-dust emission,
        on lines of sight without a direct view of the inner torus.
    eps_warm : float
        Anisotropy of the warm torus emission: the emission towards
        theta_view is proportional to P_esc(theta_view) + eps_warm
        (``numpy.inf``: isotropic, if also ``sil_abs = 0``).
    sil_abs : float
        Silicate absorption of the warm torus emission (non-positive): the
        emission towards theta_view is multiplied by
        exp[ sil_abs (1 - P_esc(theta_view)) S(lambda) ], with S the shape of
        the 10 and 20 micron silicate bands (unity at the 10 micron peak).
        ``0`` removes the silicate features of the warm torus emission; the
        hot dust keeps those of its optical depth (tau_hot).
    sil_ret : float
        Fraction, in [0, 1], of the band energy absorbed through the torus
        (warm and hot dust) that is re-emitted in the bands, towards all
        directions as the emission itself, so that lines of sight with a
        direct view of the inner torus show the bands in emission. The rest
        heats the torus and is re-emitted by the warm dust. ``1`` conserves
        the energy at every wavelength.
    """

    def __init__ (
            self, lgrid,
            Lbol = 1.e+11, theta_view = 0.576, delta = -0.36,
            TH = 900.,
            Delta = 0.7, EBV = .02,
            RL = 1.e+4,
            do_Xray = True,
            fsc = 0.01, N0 = 10.,
            fhot = 0.45, tau_hot = 3.0, eps_warm = 5.,
            sil_abs = -0.75, sil_ret = 0.45
    ) :
        if not 0. <= fsc < 1. :
            raise ValueError( 'fsc must be in [0, 1).' )
        if N0 is not None and not N0 > 1. :
            raise ValueError( 'N0 must be None or larger than 1.' )
        if not 0. <= fhot <= 1. :
            raise ValueError( 'fhot must be in [0, 1].' )
        if not tau_hot >= 0. :
            raise ValueError( 'tau_hot must be non-negative.' )
        if not eps_warm > 0. :
            raise ValueError( 'eps_warm must be positive.' )
        if not ( numpy.isfinite( sil_abs ) and sil_abs <= 0. ) :
            raise ValueError( 'sil_abs must be finite and non-positive.' )
        if not 0. <= sil_ret <= 1. :
            raise ValueError( 'sil_ret must be in [0, 1].' )
        self.lgrid = numpy.array( lgrid )
        self.disk = agn_disk( _LGRID, delta = delta )
        self.attn = agn_attenuation()
        self.dust = agn_dust( _LGRID, fhot = fhot, sigma=.2 )
        self.jets = agn_jets()
        self.xray = None
        self.components = {
            'disk_int' : numpy.zeros_like( self.lgrid ),
            'disk_obs' : numpy.zeros_like( self.lgrid ),
            'dust_obs' : numpy.zeros_like( self.lgrid ),
            'jets_obs' : numpy.zeros_like( self.lgrid ),
        }
        if do_Xray :
            self.xray = agn_xray()
            self.components['xray_obs'] = numpy.zeros_like( self.lgrid )
        self.fsc = fsc
        self.N0 = N0
        self.fhot, self.tau_hot, self.eps_warm = fhot, tau_hot, eps_warm
        self.sil_abs, self.sil_ret = float( sil_abs ), float( sil_ret )
        # grid in the silicate profile S on which the sphere average of the
        # silicate-absorbed warm torus emission is tabulated
        self._ugrid = numpy.linspace( 0., 1.001 * silicate_profile( _LGRID ).max(), 129 )
        self._Mkey = None
        # warm template, silicate profile and hot-dust optical depth on the
        # internal grid: band energy absorbed over the sphere
        self._lnL = numpy.log( _LGRID )
        self._WL = numpy.exp( self.dust._pw_fcall( self._lnL ) )
        self._SL = silicate_profile( _LGRID )
        _lh = numpy.exp( self.dust._llgrid )
        self._khL = _k_hot( _lh, self.attn.curve )
        self._khcL = _k_hot( _lh, self.attn.curve, bands = False )
        self._lw, self._lh, self._ghL, self._Lkey = 0., 0., None, None
        # Gauss-Legendre nodes in theta on [0, pi/2] (the weights include
        # sin(theta)): averages over the sphere
        _x, _w = numpy.polynomial.legendre.leggauss( 64 )
        self._thg = 0.25 * numpy.pi * ( _x + 1. )
        self._wthg = 0.25 * numpy.pi * _w * numpy.sin( self._thg )
        self._vfg = get_view_fact( self._thg )
        self._Dkey = None
        # extinction curve on the disk template grid (for the energy budget)
        self._kg = -0.4 * numpy.log(10.) * self.attn.curve( self.disk.lgrid )
        self._Tkey = None
        self._llc = None
        self.params = agn_build_params(
            Lbol = Lbol, theta_view = theta_view, delta = delta,
            TH = TH,
            Delta = Delta, EBV = EBV,
            RL = RL 
        )
        self.set_parameters( **self.params )

    @property
    def options ( self ) :
        """Constructor options that are not model parameters"""
        return dict( fsc = self.fsc, N0 = self.N0, fhot = self.fhot,
                     tau_hot = self.tau_hot, eps_warm = self.eps_warm,
                     sil_abs = self.sil_abs, sil_ret = self.sil_ret )

    def _pesc ( self, theta, Delta ) :
        """Probability of a direct view of the disk"""
        if self.N0 is None :
            return ( theta < 0.5*numpy.pi - Delta ).astype( float )
        if Delta <= 0. :
            return numpy.ones_like( theta )
        return numpy.exp( -self.N0 * numpy.exp(
            -( 0.5*numpy.pi - theta )**2 * numpy.log( self.N0 ) / ( Delta * Delta ) ) )

    def _sil_average ( self, Pg = None ) :
        """< a_w exp[ sil_abs (1 - P) S ] > over the sphere, on the grid in S"""
        ew = self.eps_warm
        if self.N0 is None :
            # P = 1 above the torus (solid angle 1 - sin Delta), 0 through it
            sinD = numpy.sin( self.attn.Delta )
            if numpy.isinf( ew ) :
                a1, a0 = 1., 1.
            else :
                a1, a0 = ( 1. + ew ) / ( self._Pavg + ew ), ew / ( self._Pavg + ew )
            return ( 1. - sinD ) * a1 + sinD * a0 * numpy.exp( self.sil_abs * self._ugrid )
        awg = numpy.ones_like( Pg ) if numpy.isinf( ew ) else ( Pg + ew ) / ( self._Pavg + ew )
        return numpy.sum( ( self._wthg * awg )[ :, None ] *
                          numpy.exp( self.sil_abs * ( 1. - Pg )[ :, None ] * self._ugrid[ None, : ] ),
                          axis = 0 )

    def _band_losses ( self ) :
        """Fraction of the warm torus luminosity absorbed in the silicate
        bands over the sphere and not re-emitted in them, and the fraction of
        the hot-dust light, at each wavelength of the internal grid, absorbed
        in the bands over the sphere and not re-emitted in them (None if
        zero)"""
        lw, gh = 0., None
        if self.sil_ret == 1. :
            return lw, gh
        if self.sil_abs != 0. :
            G = numpy.interp( self._SL, self._ugrid, self._Gu )
            lw = ( 1. - self.sil_ret ) * trap_int( self._lnL, self._WL * ( 1. - G ) )
        if self.fhot > 0. and self.tau_hot > 0. :
            E, Ec = numpy.exp( -self.tau_hot * self._khL ), numpy.exp( -self.tau_hot * self._khcL )
            tiny = numpy.finfo( float ).tiny
            Gh = ( numpy.maximum( self._Pavg + ( 1. - self._Pavg ) * E, tiny ) /
                   numpy.maximum( self._Pavg + ( 1. - self._Pavg ) * Ec, tiny ) )
            gh = ( 1. - self.sil_ret ) * ( 1. - Gh )
        return lw, gh

    def _hot_band_loss ( self ) :
        """Fraction of the hot torus luminosity absorbed in the silicate bands
        over the sphere and not re-emitted in them"""
        if self._ghL is None :
            return 0.
        D = self.dust
        return trap_int( D._llgrid, D._bbn * D._bbx( D._l4_h, D._x0_h ) * D._w_h * self._ghL )

    def set_parameters (
            self,
            Lbol = None, theta_view = None, delta = None,
            TH = None,
            Delta = None, EBV = None,
            RL = None,
            **kwargs
    ) :
        LAD2500 = None
        if self.disk.set_params( Lbol = Lbol, theta_view = theta_view, delta = delta ) :
            LAD2500 = self.disk.iso( 2500. )
        self.dust.set_params( TH = TH )
        self.attn.set_params( Delta = Delta, EBV = EBV )
        self.jets.set_params( RL = RL, theta_view = theta_view, LAD2500 = LAD2500 )
        if self.xray is not None :
            self.xray.set_params( Lbol = Lbol )
        # geometry (scalars): fraction of the disk luminosity escaping the
        # torus, f1 = < v P >, and mean escape probability < P > over the sphere
        if self._Dkey != self.attn.Delta :
            self._Dkey = self.attn.Delta
            if self.N0 is None :
                self._f1 = self.attn.fact_trigonometric1
                self._Pavg = 1. - numpy.sin( self.attn.Delta )
                if self.sil_abs != 0. :
                    self._Gu = self._sil_average()
            else :
                Pg = self._pesc( self._thg, self.attn.Delta )
                self._f1 = numpy.sum( self._wthg * self._vfg * Pg )
                self._Pavg = numpy.sum( self._wthg * Pg )
                if self.sil_abs != 0. :
                    self._Gu = self._sil_average( Pg )
            theta_view = self.disk.theta_view
        if theta_view is not None :
            self._P = self._pesc( numpy.asarray( self.disk.theta_view ), self.attn.Delta )
            # anisotropy of the warm torus emission (unit mean over the sphere)
            self._aw = ( 1. if numpy.isinf( self.eps_warm ) else
                         ( self._P + self.eps_warm ) / ( self._Pavg + self.eps_warm ) )
        # mean transmission of the polar dust over the disk spectrum
        if self._Tkey != ( self.attn.EBV, self.disk.delta ) :
            if self._Tkey is None or self._Tkey[0] != self.attn.EBV :
                self._Tg = numpy.exp( self.attn.EBV * self._kg )
            self._Tkey = ( self.attn.EBV, self.disk.delta )
            self._Tavg = trap_int( self.disk.llgrid, self.disk._emission * self._Tg )
        # fractions of Lbol absorbed by the torus and by the polar dust
        self._ftor = ( 1. - self.fsc ) * ( 1. - self._f1 )
        self._fpol = ( 1. - self.fsc ) * self._f1 * ( 1. - self._Tavg )
        # fractions of the warm (lw) and hot (lh) torus luminosity absorbed in
        # the silicate bands and not re-emitted in them: re-emitted by the
        # warm dust, whose luminosity becomes (1 - fhot + fhot lh) / (1 - lw)
        if self._Lkey != ( self._Dkey, self.dust.TH ) :
            if self._Lkey is None or self._Lkey[0] != self._Dkey :
                self._lw, self._ghL = self._band_losses()
            self._Lkey = ( self._Dkey, self.dust.TH )
            self._lh = self._hot_band_loss()
        self._kw = ( 1. - self.fhot + self.fhot * self._lh ) / ( 1. - self._lw )
        # dust seen at theta_view: warm torus and polar dust, hot torus
        self._cpw = self._ftor * self._kw * self._aw + self._fpol
        self._cbb = self._ftor * self.fhot
        self.params.update( **{
            k : v
            for k, v in locals().items()
            if k in set(self.params.keys())
            and v is not None
        } )
        return;

    def _prepare ( self, ll ) :
        """Cache the parameter-independent factors on the wavelength grid ll"""
        self._llc = numpy.array( ll, dtype = float )
        lnl = numpy.log( self._llc )
        self._lnl = lnl
        self._Skey = None
        self._k = -0.4 * numpy.log(10.) * self.attn.curve( self._llc )
        self._Ekey = None
        self._pw = numpy.exp( self.dust._pw_fcall( lnl ) )
        w = inv_sigmoid( lnl - self.dust._llb, self.dust.smooth )
        self._wh = w > 1.e-12
        self._hw = w[ self._wh ]
        self._hl4, self._hx0 = self._llc[ self._wh ]**-4, hc_k / self._llc[ self._wh ]
        self._Hkey = None
        # optical depth of the torus to the hot-dust emission, in units of its
        # value at 2e4 Angstrom: extinction curve of the polar dust in the
        # near-IR, joined around 3e4 Angstrom to the mid-IR curve of Gordon et
        # al. (2021), silicate bands included
        lh = self._llc[ self._wh ]
        self._kh = _k_hot( lh, self.attn.curve )
        self._khc = _k_hot( lh, self.attn.curve, bands = False )
        self._Akey = self._Hpkey = None
        self._Sil = silicate_profile( self._llc )
        self._Mkey = None
        # jets: the lobes do not depend on the parameters, the core on theta_view only
        self._jnu = clight['A/s'] / self._llc
        self._jpl = ( self._jnu / 5.e+9 )**( 1. - self.jets.aflat )
        self._jlobe = self.jets.lobes( self._jnu )
        self._Jkey = None
        if self.xray is not None :
            self._xr = self.xray.shape( self._llc )
        
    def __call__ ( self, ll, **kwargs ) :
        self.set_parameters( **kwargs )
        if not ( ll is self._llc or ( self._llc is not None and
                                      ll.shape == self._llc.shape and
                                      numpy.array_equal( ll, self._llc ) ) ) :
            self._prepare( ll )
        # disk (shape depends on delta only)
        if self._Skey != self.disk.delta :
            self._Skey = self.disk.delta
            ret1 = self.disk._fcall( self._lnl )
            self._S = numpy.where( ret1 > _LOGTINY, numpy.exp( ret1 ), 0. )
        # polar-dust transmission (depends on EBV only)
        if self._Ekey != self.attn.EBV :
            self._Ekey = self.attn.EBV
            self._T = numpy.exp( self.attn.EBV * self._k )
        iso = self.disk.Lbol * self._S
        self.components['disk_int'] = self.disk.view_fact * iso
        self.components['disk_obs'] = iso * (
            self.disk.view_fact * self._P * self._T + self.fsc * ( 1. - self._f1 * self._T ) )
        # dust
        D = self.dust
        if self._Hkey != D.TH :
            self._Hkey = D.TH
            self._hot = D._bbn * D._bbx( self._hl4, self._hx0 ) * self._hw
        if self._Akey != ( self._P.item(), self._Pavg ) :
            self._Akey = ( self._P.item(), self._Pavg )
            # escape of the hot-dust emission: unobscured with probability P,
            # through the torus otherwise; unit mean over the sphere
            if self._Hpkey != self._Pavg :
                self._Hpkey = self._Pavg
                tiny = numpy.finfo( float ).tiny
                self._Eh = numpy.exp( -self.tau_hot * self._kh )
                if self.sil_ret == 1. :
                    self._hden = numpy.maximum( self._Pavg + ( 1. - self._Pavg ) * self._Eh, tiny )
                else :
                    # continuum anisotropy times band absorption; the fraction
                    # sil_ret of the absorbed band light is redistributed over
                    # the sphere at each wavelength
                    Ec = numpy.exp( -self.tau_hot * self._khc )
                    self._hden = numpy.maximum( self._Pavg + ( 1. - self._Pavg ) * Ec, tiny )
                    Gh = numpy.maximum( self._Pavg + ( 1. - self._Pavg ) * self._Eh, tiny ) / self._hden
                    self._hret = 1. - self.sil_ret + self.sil_ret / Gh
            E = self._Eh
            if self.sil_ret == 1. :
                self._ah = ( self._P + ( 1. - self._P ) * E ) / self._hden
            else :
                self._ah = ( self._P + ( 1. - self._P ) * E ) / self._hden * self._hret
        if self.sil_abs == 0. :
            dust = self._cpw * self._pw
        else :
            if self._Mkey != ( self._P.item(), self._Dkey ) :
                self._Mkey = ( self._P.item(), self._Dkey )
                # silicate absorption towards theta_view; the fraction sil_ret
                # of the absorbed band light is redistributed over the sphere
                # at each wavelength
                G = numpy.interp( self._Sil, self._ugrid, self._Gu )
                M = numpy.exp( self.sil_abs * ( 1. - self._P ) * self._Sil )
                self._Msil = ( M / G if self.sil_ret == 1. else
                               M * ( 1. - self.sil_ret + self.sil_ret / G ) )
            dust = ( self._ftor * self._kw * self._aw * self._Msil + self._fpol ) * self._pw
        dust[ self._wh ] += self._cbb * self._ah * self._hot
        self.components['dust_obs'] = dust * self.disk.Lbol
        if self._Jkey != self.jets.theta_view :
            self._Jkey = self.jets.theta_view
            self._jcore = self.jets.core( self._jnu, self._jpl )
        self.components['jets_obs'] = self.jets.norm * ( self._jcore + self._jlobe )
        if self.xray is not None :
            self.components['xray_obs'] = self.xray.Lnorm * self._xr
            return (
                self.components['disk_obs'] +
                self.components['dust_obs'] +
                self.components['jets_obs'] +
                self.components['xray_obs']
            ) / ll
        return (
            self.components['disk_obs'] +
            self.components['dust_obs'] +
            self.components['jets_obs']
        ) / ll

    def emission ( self, *args, **kwargs ) :
        return self.__call__( *args, **kwargs )
        
#######################################################################################
