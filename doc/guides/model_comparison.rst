.. _model_comparison:

Comparing models: evidence and Bayes factors
============================================

A single fit tells you which parameter values a model allows. When several
models could describe the same source (with or without an AGN, two
star-formation histories, two SSP libraries, with or without a noise model,
...) the question becomes which model the data prefer. GalaPy answers it with
the Bayesian evidence computed by the nested samplers, and with the tools in
:mod:`galapy.analysis.model_comparison`.

This guide covers what the evidence is and when two evidences can be compared,
how to set up the runs, how to compute and read a Bayes factor, how much to
trust it, and how to compare models over a whole catalogue.

The evidence and the Bayes factor
---------------------------------

For a model :math:`M` with parameters :math:`\theta`, prior
:math:`\pi(\theta\,|\,M)` and likelihood :math:`\mathcal{L}(\theta) =
P(D\,|\,\theta, M)` of the data :math:`D`, the evidence (or marginal
likelihood) is

.. math::

   Z = P(D\,|\,M) = \int \mathcal{L}(\theta)\, \pi(\theta\,|\,M)\, \mathrm{d}\theta ,

the probability of the data under the model, averaged over its prior. Given
two models fitted to the same data, the ratio of their evidences is the Bayes
factor

.. math::

   B_{12} = \frac{Z_1}{Z_2} , \qquad
   \frac{P(M_1\,|\,D)}{P(M_2\,|\,D)} = B_{12}\, \frac{P(M_1)}{P(M_2)} ,

which turns the prior odds of the two models into their posterior odds. GalaPy
works with logarithms: :math:`\ln B_{12} = \ln Z_1 - \ln Z_2`, positive when
the data favour model 1.

The evidence rewards a good fit, but it also penalises prior volume that the
data do not need: a model with an extra free parameter is favoured only if the
improvement in the fit outweighs the spread of its prior over values the data
exclude. This is the built-in Occam's razor of Bayesian model comparison. It
also means that **the evidence depends on the priors**: for a well-constrained
parameter with a uniform prior, doubling the prior range lowers
:math:`\ln Z` by about :math:`\ln 2`. Choose the prior ranges of the
parameters that differ between the models with as much care as the models
themselves, and give the parameters the models share the same priors.

Only the nested samplers compute the evidence: run the fits with
``sampler = 'dynesty'`` or ``sampler = 'nautilus'``. ``emcee`` runs have no
evidence and cannot be compared this way.

When two evidences can be compared
----------------------------------

The ratio of two evidences is a Bayes factor between the models only if the
two likelihoods are normalised probability densities of the **same data**:

* the same bands, fluxes, errors and upper limits, and the same ``aux_data``
  when a custom likelihood reads it;
* the same flux units;
* the same treatment of the upper limits (``method_uplims``): with ``'chi2'``
  the limits enter as densities, with ``'simple'`` and ``'S12'`` as
  probabilities, so evidences obtained with ``'chi2'`` cannot be compared with
  those obtained with the other two methods (``'simple'`` and ``'S12'`` can be
  compared with each other);
* the same likelihood function. Two different likelihoods of the same data can
  formally be compared, but then the Bayes factor measures the likelihoods as
  much as the models (see :ref:`custom_likelihood`).

Variants with and without a noise model can be compared: the built-in
likelihood is normalised in both cases.

.. warning::

   Up to v0.6.2, the built-in likelihood of runs **without** a noise model
   lacked its normalisation terms, so their log-evidences differ by a constant
   from those of later versions (see the note on ``method_uplims`` in
   :ref:`import_obs_data`). Do not compare evidences of such runs made with
   v0.6.2 or earlier with evidences of runs made with later versions, nor
   with runs with a noise model made with any version. ``bayes_factor`` does
   not check this; the version of galapy that wrote an HDF5 results file is
   stored in its metadata:

   .. code-block:: python

      from galapy.io.hdf5 import load_from_hdf5
      load_from_hdf5( 'src_A_AGNTrue_dynesty_results.galapy.hdf5' )['metadata']['galapy_version']

Setting up the runs
-------------------

The simplest way to compare models on the same source is to list them in the
``models`` hyperparameter of one parameter file (see
:ref:`catalogue_param_file`): every variant is then fitted to exactly the same
data, with the same likelihood, sampler settings and shared priors, which
guarantees the conditions above.

.. code-block:: python

   # in the parameter file (single source or catalogue)
   sampler = 'dynesty'
   run_id  = [ 'src_A', 'src_B' ]
   models  = [
       dict( do_AGN = False ),
       dict( do_AGN = True ),
   ]

Each ``(source, variant)`` pair is an independent fit, written to its own
results file, whose name carries a suffix encoding the keys that vary across
the variants: here ``src_A_AGNFalse_dynesty_results.galapy.hdf5`` and
``src_A_AGNTrue_dynesty_results.galapy.hdf5`` for the first source (with
``_results_light`` instead of ``_results`` when ``store_lightweight = True``).

Comparisons that cannot be expressed as variants of one parameter file (only
the keys listed in :ref:`catalogue_param_file` can change across variants)
need separate parameter files. Give them different ``output_directory``
values, so that their results cannot overwrite each other, and make sure they
share the data and every setting the comparison does not concern.

Computing a Bayes factor
------------------------

Load the two results files and pass the two
:class:`~galapy.sampling.Results.Results` objects to
:func:`~galapy.analysis.model_comparison.bayes_factor`:

.. code-block:: python

   from galapy.sampling.Results import load_results
   from galapy.analysis.model_comparison import bayes_factor, jeffreys_scale

   res_noagn = load_results( 'src_A_AGNFalse_dynesty_results.galapy.hdf5' )
   res_agn   = load_results( 'src_A_AGNTrue_dynesty_results.galapy.hdf5' )

   log_bf = bayes_factor( res_agn, res_noagn )   # ln B = ln Z_agn - ln Z_noagn
   print( f'ln B = {log_bf:.2f}:', jeffreys_scale( log_bf ) )

The order of the arguments sets the sign: a positive value favours the first
model. Given two ``Results`` objects, ``bayes_factor`` also checks that they
can be compared, and warns when

* they were fitted to different data (bands, fluxes, errors, upper limits or
  ``aux_data``), naming the fields that differ;
* they used different likelihood functions, or both used a custom one (the
  results files record the likelihood used, see :ref:`custom_likelihood`).

It cannot detect a different ``method_uplims``, different flux units in two
otherwise identical datasets, or the change of convention described in the
warning above. ``bayes_factor`` also accepts two log-evidences as plain
numbers (``bayes_factor( res_agn.logz, res_noagn.logz )``), in which case
nothing is checked. It raises ``ValueError`` when a run has no evidence
(``emcee``) or when a log-evidence is NaN, and warns when a log-evidence is
infinite, which usually means that a run failed.

:func:`~galapy.analysis.model_comparison.jeffreys_scale` turns
:math:`\ln B_{12}` into a qualitative statement, on a Jeffreys-type scale with
the following thresholds:

=======================  ======================  ==================
:math:`|\ln B_{12}|`     odds                    label
=======================  ======================  ==================
< 1                      < 2.7 : 1               ``Inconclusive``
1 -- 2.5                 2.7 -- 12 : 1           ``Moderate``
2.5 -- 5                 12 -- 148 : 1           ``Strong``
:math:`\geq 5`           :math:`\geq` 148 : 1    ``Decisive``
=======================  ======================  ==================

followed by the favoured model (``'... evidence in favour of model 1'`` for
:math:`\ln B_{12} \geq 0`, ``model 2`` otherwise). Thresholds and wording of
such scales differ across the literature, so report :math:`\ln B_{12}` itself
together with the label.

How much to trust the result
----------------------------

A log-evidence estimated by nested sampling has a statistical uncertainty.
For ``dynesty`` runs it is stored in the results as ``logzerr``; for
independent runs the uncertainty on :math:`\ln B_{12}` is

.. math::

   \sigma_{\ln B} = \sqrt{\sigma_{\ln Z_1}^2 + \sigma_{\ln Z_2}^2} .

.. code-block:: python

   import numpy
   err = numpy.hypot( res_agn.logzerr, res_noagn.logzerr )
   print( f'ln B = {log_bf:.2f} +/- {err:.2f}' )

``nautilus`` runs store no uncertainty (``logzerr`` is ``None``). In both
cases, before drawing conclusions from a Bayes factor close to a threshold,
check that it is stable: rerun the fits with more live points (e.g. a larger
``nlive_init`` in ``sampling_kw`` for ``dynesty``) or with a different
sampler, and compare. A difference much smaller than the uncertainty, or
than the scatter between reruns, is not evidence for either model.

The evidence only ranks the models that were compared: a decisive Bayes
factor says that one model describes the data much better than the other, not
that it describes them well. Check the best fit and the residuals of the
favoured model too (see :doc:`../notebooks/results_analysis`).

Comparing models over a catalogue
---------------------------------

With ``N`` sources and ``K`` variants in a catalogue parameter file, every
source gets ``K`` results files. The comparison is then a loop over the
sources:

.. code-block:: python

   import os
   from galapy.sampling.Results import load_results
   from galapy.analysis.model_comparison import bayes_factor

   outdir  = 'output'
   sources = [ 'src_A', 'src_B' ]   # the run_id list of the parameter file

   log_bf = {}
   for src in sources :
       res = [ load_results( os.path.join( outdir, f'{src}_{sfx}_dynesty_results.galapy.hdf5' ) )
               for sfx in ( 'AGNTrue', 'AGNFalse' ) ]
       log_bf[ src ] = bayes_factor( *res )

Loading a lightweight results file recomputes all the derived quantities of
every sample, which can be slow for large catalogues. When only the
evidences are needed, they can be read directly from the files, which skips
that computation, but also the checks of ``bayes_factor``:

.. code-block:: python

   from galapy.io.hdf5 import load_from_hdf5

   def read_logz ( path ) :
       r = load_from_hdf5( path )['results']
       return r['logz'], r['logzerr']

This is safe for variants of one parameter file, which share data and
likelihood by construction.

Posterior summaries of raw samples
----------------------------------

:mod:`galapy.analysis.model_comparison` also provides stateless versions of
the posterior estimators of :class:`~galapy.sampling.Results.Results`
(:func:`~galapy.analysis.model_comparison.weighted_quantile`,
:func:`~galapy.analysis.model_comparison.weighted_mean`,
:func:`~galapy.analysis.model_comparison.weighted_std` and
:func:`~galapy.analysis.model_comparison.credible_interval`), which work on
plain arrays of samples, log-likelihoods and weights. They are useful for
quantities computed outside a ``Results`` object, e.g. a function of
parameters from two different runs:

.. code-block:: python

   from galapy.analysis.model_comparison import weighted_quantile, credible_interval

   i   = list( res_agn.get_handler().par_free ).index( 'galaxy.age' )
   age = res_agn.samples[ :, i ]                  # sampled values (log10 for log-sampled parameters)
   q16, q50, q84 = weighted_quantile( age, [ 0.16, 0.5, 0.84 ], weights = res_agn.weights )
   low, upp = credible_interval( age, res_agn.logl, percent = 0.68,
                                 centre = 'median', weights = res_agn.weights )
