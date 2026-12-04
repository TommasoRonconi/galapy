import numpy
from scipy.special import log_ndtr

from galapy.sampling.Observation import canonical_uplims

# All the functions computing a sum of terms over bands return it in the
# chi-square convention, i.e. as -2 times a log-likelihood, so that
# gaussian_loglikelihood is -0.5 times the sum of the detection and
# upper-limit terms.

#############################################################################################

def simple_uplim ( data, error, model ) :
    """Upper-limit term of the ``'simple'`` method (-2 ln L convention).

    The limit is a hard cut: the probability of the data is 1 if the model
    flux does not exceed the limit, 0 otherwise. The errors are not used.

    Returns
    -------
    float
        ``0.`` if ``model <= data`` in every band, ``numpy.inf`` otherwise
        (including NaN model fluxes).
    """
    data = numpy.asarray( data )
    model = numpy.asarray( model )

    if numpy.any( ~( model <= data ) ) :
        return numpy.inf
    return 0.

#############################################################################################

def chi2_uplim ( data, error, model ) :
    r"""Upper-limit term of the ``'S12'`` method (-2 ln L convention).

    Sawicki (2012, eq. A10): the probability that a measurement with Gaussian
    error ``error`` around the model flux falls below the limit ``data``,
    i.e. :math:`\Phi(z)` with :math:`z = (d - m)/\sigma` and
    :math:`\Phi` the standard normal CDF.

    Returns
    -------
    float
        :math:`-2 \sum_j \ln\Phi(z_j)`, computed with
        ``scipy.special.log_ndtr`` (accurate far in the tail). ``numpy.inf``
        if any term is NaN or zero probability.

    Notes
    -----
    Up to v0.6.2 this returned
    :math:`-2 \sum_j \ln[\sqrt{2\pi}\,\sigma_j\,\Phi(z_j)]`, which is not
    a normalised term, and lost precision for :math:`z \lesssim -7`.
    """
    d, e, m = numpy.asarray( data ), numpy.asarray( error ), numpy.asarray( model )
    with numpy.errstate( divide = 'ignore', invalid = 'ignore' ) :
        lnphi = log_ndtr( ( d - m ) / e )
    value = -2. * numpy.sum( lnphi )
    return value if not numpy.isnan( value ) else numpy.inf

#############################################################################################

def chi2 ( data, error, model ) :
    r"""Chi-square of the residuals, :math:`\sum_k [(d_k - m_k)/\sigma_k]^2`.
    Not a normalised term: see :func:`gaussian_deviance`."""
    d, e, m = numpy.asarray(data), numpy.asarray(error), numpy.asarray(model)
    chi = ( d - m ) / e
    return numpy.sum( chi * chi )

#############################################################################################

def gaussian_deviance ( data, error, model ) :
    r"""Gaussian term of detections, and of upper limits with ``'chi2'``
    (-2 ln L convention).

    Returns
    -------
    float
        :math:`-2 \sum_k \ln\mathcal{N}(d_k\,|\,m_k, \sigma_k) =
        \sum_k [(d_k - m_k)/\sigma_k]^2 + \sum_k \ln(2\pi\sigma_k^2)`.
    """
    e = numpy.asarray( error )
    return chi2( data, e, model ) + numpy.sum( numpy.log( 2. * numpy.pi * e * e ) )

#############################################################################################

f_uplims = { 'simple' : simple_uplim, 'chi2' : gaussian_deviance, 'S12' : chi2_uplim }
""" Upper-limit term of each valid value of ``method_uplims`` (-2 ln L convention)."""

#############################################################################################

def gaussian_loglikelihood ( data, error, model, uplims, method_uplims = 'simple' ) :
    r"""Normalised Gaussian log-likelihood of photometric data with upper limits.

    .. math::

       \ln\mathcal{L} = \sum_{i\in\mathcal{D}} \ln\mathcal{N}(d_i\,|\,m_i,\sigma_i)
       + \sum_{j\in\mathcal{U}} \ell_j,
       \qquad
       \ln\mathcal{N}(d\,|\,m,\sigma) = -\frac{1}{2}\left(\frac{d-m}{\sigma}\right)^2
       - \frac{1}{2}\ln(2\pi\sigma^2),

    where :math:`\mathcal{D}` are the detections, :math:`\mathcal{U}` the
    upper limits, and the term :math:`\ell_j` of a limit depends on
    ``method_uplims``:

    * ``'simple'``: a hard cut, :math:`\ell_j = 0` if :math:`m_j \le d_j`
      and :math:`-\infty` otherwise (the errors of the limits are not used);
    * ``'chi2'``: the limit is treated as a detection,
      :math:`\ell_j = \ln\mathcal{N}(d_j\,|\,m_j,\sigma_j)`;
    * ``'S12'``: the probability that the measurement falls below the limit
      (Sawicki 2012), :math:`\ell_j = \ln\Phi[(d_j - m_j)/\sigma_j]`.

    Parameters
    ----------
    data, error, model : array-like
        Observed fluxes (or limits), their errors and the model fluxes, in
        the same units and band order.
    uplims : array-like of bool
        ``True`` for the bands that are upper limits (integers 0/1 are
        accepted).
    method_uplims : str
        ``'simple'`` (default), ``'chi2'`` or ``'S12'``.

    Returns
    -------
    float
        The log-likelihood, or ``-numpy.inf`` when it is not finite (e.g. a
        model flux above a ``'simple'`` limit, a NaN, a zero error on a
        detection).

    Raises
    ------
    ValueError
        If ``method_uplims`` is not one of the valid methods.

    Notes
    -----
    The value is a normalised log-density of the data, so evidences computed
    with it are comparable with those of any other normalised likelihood of
    the same data, with the same upper-limit treatment and in the same units.
    Up to v0.6.2 it returned
    :math:`-\frac{1}{2}(\chi^2_{\mathcal{D}} + u)`, without the
    :math:`-\frac{1}{2}\ln(2\pi\sigma^2)` terms.
    """
    try :
        f_uplim = f_uplims[ method_uplims ]
    except ( KeyError, TypeError ) :
        raise ValueError(
            f'method_uplims = {method_uplims!r} is not valid, valid methods '
            f'are {list( f_uplims.keys() )}.'
        ) from None

    data   = numpy.asarray( data )
    error  = numpy.asarray( error )
    model  = numpy.asarray( model )
    uplims = canonical_uplims( uplims )
    detect = ~uplims

    with numpy.errstate( divide = 'ignore', invalid = 'ignore', over = 'ignore' ) :
        dev = ( gaussian_deviance( data[detect], error[detect], model[detect] ) +
                f_uplim( data[uplims], error[uplims], model[uplims] ) )
    llike = -0.5 * dev
    return llike if numpy.isfinite( llike ) else -numpy.inf

#############################################################################################

def transform_to_prior_unit_cube ( values, prior_limits ) :
    """ Maps the values of the parameters in the unit-cube prior, considered as uniform.
    
    Parameters
    ----------
    values : scalar or array-like
      value(s) of the parameters 
    prior_limits : array-like
      array with the lower/upper bounds of the uniform prior
      associated to each parameter listed in 'values'. 
      Shape should be Nx2 where N == len(values).

    Returns
    -------
    : scalar or array-like
    values mapped within the limits of the prior (all values in the [0.,1.) interval)
    """
    
    x = numpy.asarray( values ) 

    pmin, pmax = numpy.asarray( prior_limits ).T
    delta = pmax-pmin
    x *= delta
    x += pmin
        
    return x    

#############################################################################################
