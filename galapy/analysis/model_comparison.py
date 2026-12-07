######################################################################################
# External imports

import numpy
import warnings

######################################################################################
# Internal imports

from galapy.internal.utils import (
    quantile_weighted,
    get_credible_interval,
    find_nearest,
)
from galapy.sampling.Results import _default_loglikelihood_name

######################################################################################
# General posterior estimators
# These are stateless functions that operate on raw (values, weights) arrays,
# generalising the class methods of galapy.sampling.Results.GalaxyResults.

def weighted_quantile ( values, quantiles, weights = None ) :
    """ Weighted quantile of an array.

    Parameters
    ----------
    values : array-like, shape (N,) or (N, M)
    quantiles : scalar or array-like, values in [0, 1]
    weights : array-like, shape (N,), optional

    Returns
    -------
    numpy.ndarray
    """
    return quantile_weighted( values, quantiles, weights = weights )

def weighted_mean ( values, weights = None ) :
    """ Weighted mean along axis 0.

    Parameters
    ----------
    values : array-like, shape (N,) or (N, M)
    weights : array-like, shape (N,), optional

    Returns
    -------
    scalar or numpy.ndarray
    """
    if weights is None :
        return numpy.mean( values, axis = 0 )
    w = numpy.asarray( weights )
    mask = w > 0
    return numpy.average( numpy.asarray( values )[mask],
                          weights = w[mask], axis = 0 )

def weighted_std ( values, weights = None ) :
    """ Weighted standard deviation along axis 0.

    Parameters
    ----------
    values : array-like, shape (N,) or (N, M)
    weights : array-like, shape (N,), optional

    Returns
    -------
    scalar or numpy.ndarray
    """
    mean = weighted_mean( values, weights )
    v    = numpy.asarray( values )
    if weights is None :
        return numpy.std( v, axis = 0 )
    w    = numpy.asarray( weights )
    mask = w > 0
    return numpy.sqrt(
        numpy.average( ( v[mask] - mean ) ** 2,
                       weights = w[mask], axis = 0 )
    )

def credible_interval ( values, logl, percent = 0.68,
                        centre = 'bestfit', weights = None ) :
    """ Credible interval for a 1-D marginal posterior.

    Parameters
    ----------
    values : array-like, shape (N,)
        Samples of the quantity of interest.
    logl : array-like, shape (N,)
        Log-likelihood values corresponding to each sample.
    percent : float, optional
        Probability mass enclosed by the interval (default 0.68).
    centre : str, optional
        'bestfit' (default), 'mean', or 'median'.
    weights : array-like, shape (N,), optional
        Sample weights. Uniform if None.

    Returns
    -------
    low, upp : float
        Distances from the centre to the lower and upper bounds.
        Returns (-inf, upp) for an upper limit and (low, +inf) for a
        lower limit when the distribution is one-sided.
    """
    v = numpy.asarray( values )
    if centre == 'bestfit' :
        idcentre = numpy.asarray( logl ).argmax()
    elif centre == 'mean' :
        idcentre = find_nearest( v, weighted_mean( v, weights ) )
    elif centre == 'median' :
        idcentre = find_nearest( v, weighted_quantile( v, 0.5, weights ) )
    else :
        raise ValueError(
            "``centre`` must be one of ('bestfit', 'mean', 'median')"
        )
    low, upp = get_credible_interval( v, idcentre, percent, weights )
    if low is None :
        return -numpy.inf, upp
    if upp is None :
        return low, +numpy.inf
    return v[idcentre] - low, upp - v[idcentre]

######################################################################################
# Bayesian model comparison

def _unpack_evidence ( arg ) :
    """ Accept either a raw log-evidence or a ``Results``-like object.

    Returns
    -------
    logz : float
    loglikelihood_name : str or None
        Provenance marker of the likelihood used, when available.
    """
    if hasattr( arg, 'logz' ) :
        return arg.logz, getattr( arg, 'loglikelihood_name', None )
    return arg, None

def _unpack_observation ( arg ) :
    """ Dumped observation of a ``Results``-like object, or None. """
    obs = getattr( arg, '_obs', None )
    if obs is None or not hasattr( obs, 'get' ) :
        return None
    return obs

def _same_values ( a, b ) :
    """ Equality of two stored values, with NaN equal to NaN. """
    if isinstance( a, str ) or isinstance( b, str ) :
        return isinstance( a, str ) and isinstance( b, str ) and a == b
    try :
        a, b = numpy.asarray( a ), numpy.asarray( b )
        if a.dtype.kind in 'fc' or b.dtype.kind in 'fc' :
            return bool( numpy.array_equal( a, b, equal_nan = True ) )
        return bool( numpy.array_equal( a, b ) )
    except ( TypeError, ValueError ) :
        return False

def _observation_differences ( obs1, obs2 ) :
    """ Names of the fields in which two dumped observations differ. """
    diff = []
    if obs1.get( 'bands' ) != obs2.get( 'bands' ) :
        return [ 'bands' ]
    for key in ( 'fluxes', 'errors', 'uplims' ) :
        if not _same_values( obs1.get( key ), obs2.get( key ) ) :
            diff.append( key )
    aux1, aux2 = obs1.get( 'aux' ) or {}, obs2.get( 'aux' ) or {}
    for key in sorted( set( aux1 ) | set( aux2 ) ) :
        if key not in aux1 or key not in aux2 or \
           not _same_values( aux1[ key ], aux2[ key ] ) :
            diff.append( f'aux_data[{key!r}]' )
    return diff

def bayes_factor ( logz1, logz2 ) :
    """ Log Bayes factor ln(B_12) = logz1 - logz2.

    A positive value favours model 1; a negative value favours model 2.

    Parameters
    ----------
    logz1, logz2 : float or galapy.sampling.Results.Results
        Natural log-evidences of the two models, or the two ``Results``
        objects themselves. In the latter case the likelihoods used by the two
        runs are checked for compatibility and a warning is issued when they
        differ, or when a custom likelihood was used; the data the two runs
        were fitted to (bands, fluxes, errors, upper limits and auxiliary
        data) are also compared, and a warning is issued when they differ.

    Returns
    -------
    float
        ln(B_12) = logz1 - logz2.

    Raises
    ------
    ValueError
        If either evidence is ``None``, i.e. the run does not provide an
        evidence estimate (emcee, being a pure MCMC sampler, computes none:
        Bayes factors require nested-sampling runs, dynesty or nautilus).
        Also if either evidence is NaN, or if both are infinite with the same
        sign, since the difference is then undefined.

    Warns
    -----
    UserWarning
        If exactly one of the evidences is infinite, or they are infinite
        with opposite signs: the returned value is then infinite, which
        usually means that one of the runs failed rather than that the data
        favour a model infinitely.
    UserWarning
        If both arguments are ``Results`` objects fitted to different data.

    Notes
    -----
    A ratio of evidences is a Bayes factor only if both likelihoods are
    normalised probability densities of the *same data*, with the same
    treatment of upper limits and in the same units. Runs fitted to different
    data (e.g. with and without an external stellar-mass constraint) are
    never comparable. Two different likelihood functions of the same data
    (e.g. different error models) can be compared, but then the Bayes factor
    is about the likelihoods as much as about the galaxy models.
    """
    z1, name1 = _unpack_evidence( logz1 )
    z2, name2 = _unpack_evidence( logz2 )

    if z1 is None or z2 is None :
        raise ValueError(
            'One of the two runs does not provide an evidence estimate '
            '(logz is None). Only nested-sampling runs (dynesty, nautilus) '
            'compute the Bayesian evidence; emcee runs cannot be compared '
            'through a Bayes factor.'
        )

    if numpy.isnan( z1 ) or numpy.isnan( z2 ) :
        raise ValueError(
            f'One of the two log-evidences is NaN (logz1 = {z1}, '
            f'logz2 = {z2}): the corresponding run did not produce a valid '
            'evidence estimate.'
        )
    if numpy.isinf( z1 ) or numpy.isinf( z2 ) :
        if z1 == z2 :
            raise ValueError(
                f'Both log-evidences are {z1}: their difference is '
                'undefined.'
            )
        warnings.warn(
            f'Infinite log-evidence (logz1 = {z1}, logz2 = {z2}): the log '
            'Bayes factor is infinite. This usually means that one of the '
            'runs failed; check both before interpreting the result.'
        )

    if name1 is not None and name2 is not None :
        if name1 != name2 :
            warnings.warn(
                'The two runs used different log-likelihoods '
                f'("{name1}" and "{name2}"). The returned value is a Bayes '
                'factor only if both are normalised densities of the same '
                'data, with the same treatment of upper limits; even then it '
                'compares the likelihoods as much as the galaxy models.'
            )
        elif name1 != _default_loglikelihood_name :
            warnings.warn(
                f'Both runs used the custom log-likelihood "{name1}" instead '
                'of galapy\'s built-in one. The Bayes factor is meaningful '
                'only insofar as that likelihood is a valid sampling '
                'distribution for the data.'
            )

    obs1, obs2 = _unpack_observation( logz1 ), _unpack_observation( logz2 )
    if obs1 is not None and obs2 is not None :
        diff = _observation_differences( obs1, obs2 )
        if diff :
            warnings.warn(
                'The two runs were fitted to different data (they differ in '
                f'{", ".join(diff)}). Evidences of different datasets are not '
                'comparable and the returned value is not a Bayes factor '
                'about the models.'
            )

    return z1 - z2

def jeffreys_scale ( log_bf ) :
    """ Classify a log Bayes factor using the Jeffreys (1961) scale.

    Parameters
    ----------
    log_bf : float
        ln(B_12) as returned by :func:`bayes_factor`.

    Returns
    -------
    str
        Qualitative strength of evidence in favour of the model with the
        higher evidence (positive log_bf → model 1; negative → model 2).

    Raises
    ------
    ValueError
        If ``log_bf`` is NaN, which would otherwise fall through every
        threshold and be reported as the strongest category.
    """
    if numpy.isnan( log_bf ) :
        raise ValueError(
            'log_bf is NaN: no valid Bayes factor to classify.'
        )
    abf = abs( log_bf )
    if abf < 1.0 :
        label = 'Inconclusive'
    elif abf < 2.5 :
        label = 'Moderate'
    elif abf < 5.0 :
        label = 'Strong'
    else :
        label = 'Decisive'
    favoured = 1 if log_bf >= 0 else 2
    return f'{label} evidence in favour of model {favoured}'
