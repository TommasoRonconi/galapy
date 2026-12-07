.. _custom_likelihood:

Using a custom likelihood
=========================

By default ``galapy-fit`` scores every proposed parameter set with the built-in
Gaussian log-likelihood, :func:`galapy.sampling.Run.loglikelihood`. For most
photometric fits this is the right choice: it assumes the flux measurements are
independent and normally distributed around the model, with the quoted
1-:math:`\sigma` errors, and it treats non-detections according to the
``method_uplims`` hyperparameter. It is normalised: it returns the logarithm
of a probability density of the data, including the
:math:`-\frac{1}{2}\ln(2\pi\sigma^2)` terms.

There are cases in which it is not what you want, for instance

* you have an external, independent estimate of a physical property of the
  source (say, the total stellar mass from spectroscopy or dynamics) and
  want the photometric fit to be consistent with it;
* your photometry has outliers and you would rather use a heavier-tailed
  distribution than a Gaussian, so that a single discrepant band does not
  dominate the fit;
* the errors are correlated across bands and you have a covariance matrix.

For these situations the likelihood can be replaced wholesale from the
parameter file, through the ``loglikelihood`` hyperparameter.

.. warning::

   Replacing the likelihood changes the statistical meaning of the whole run:
   the posterior, the errors and the evidence all depend on it. This is an
   advanced feature and it is entirely your responsibility to make sure the
   function you provide is a valid sampling distribution for your data.

Properties of the custom loglikelihood 
--------------------------------------

A log-likelihood usable by galapy is any callable with the signature

.. code-block:: python

   def my_loglikelihood ( par, state, **kwargs ) :
       ...
       return llike

where

``par``
   1-D :class:`numpy.ndarray` with the current values of the free parameters,
   ordered as ``state.handler.par_free``.

``state``
   The :class:`galapy.sampling.Run.PipelineState` of the run. It gives access
   to everything the likelihood may need:

   * ``state.handler`` — the :class:`galapy.Handlers.ModelParameters`
     instance; ``state.handler.return_nested(par)`` converts the flat vector
     into the nested ``{'galaxy': {...}, 'noise': {...}}`` dictionaries
     expected by the models;
   * ``state.model`` — the :class:`galapy.Galaxy.PhotoGXY` galaxy model;
   * ``state.noise`` — the noise model, or ``None`` if the run has none;
   * ``state.data`` — the :class:`galapy.sampling.Observation.Observation`
     being fitted, with the ``fluxes``, ``errors`` and ``uplims`` arrays, the
     photometric system ``pms``, and the dictionary ``aux`` of auxiliary data
     of the object (see :ref:`custom_likelihood_aux`).

``**kwargs``
   Extra keyword arguments forwarded by the sampler through ``logl_kw``.
   Currently this is only ``method_uplims``, but **always accept**
   ``**kwargs``: a function without it will raise a :class:`TypeError` as soon
   as sampling starts, and galapy warns about this at load time.

The function **must**

1. return a **scalar** — not a length-1 array, not a ``nan``;
2. return ``-numpy.inf`` whenever the model rejects the parameters, i.e. when
   ``state.model.set_parameters`` raises :class:`RuntimeError` (this happens
   routinely, e.g. when the proposed age exceeds the age of the Universe at
   the proposed redshift, so it is not an error condition — it is how the
   sampler learns the boundary of the allowed region);
3. return ``-numpy.inf`` whenever the computed value is not finite;
4. evaluate the model inside a ``numpy.errstate(all='ignore')`` context —
   overflows and divisions by zero are expected in the far tails of the prior
   and must not be allowed to raise or to spam the output.

Points 2–4 are not optional bookkeeping: a likelihood that raises, or that
returns ``nan``, will either abort a run hours into it or silently corrupt the
posterior.

.. _custom_likelihood_aux:

Per-object data: ``aux_data``
-----------------------------

A likelihood often needs numbers that belong to the object being fitted —
an external measurement and its error, a flag, a redshift-dependent
calibration. These are part of the **dataset**, exactly like the fluxes, and
are given in the observation block of the parameter file through the
``aux_data`` hyperparameter:

.. code-block:: python

   aux_data = { 'logmstar' : 10.65, 'logmstar_err' : 0.15 }

The likelihood reads them as ``state.data.aux['logmstar']``. They are stored
with the observation in the results files (full and lightweight), so every
fit keeps a record of the data it used, and
:func:`~galapy.sampling.Results.Results.get_observation` gives them back:

.. code-block:: python

   >>> res.get_observation().aux
   {'logmstar': 10.65, 'logmstar_err': 0.15}

``aux_data`` is a dictionary whose keys are names made of letters, digits and
underscores (valid Python identifiers) and whose values are numbers, booleans,
strings, or arrays of numbers or booleans. Anything else is rejected when the
parameter file is read. Use ``numpy.nan`` to flag a missing value, and let the
likelihood skip the corresponding term (see the example below).

.. note::

   Arrays are stored as given. Unlike the fluxes, they are **not** re-ordered
   to the order of the photometric system, which sorts the bands by
   wavelength: a per-band array (e.g. a covariance matrix) must already follow
   the order of ``state.data.pms.keys``.

The built-in likelihood ignores ``aux_data``: providing it without a custom
likelihood triggers a warning.

A complete example: adding a stellar-mass constraint
----------------------------------------------------

Take the first case of the list above: an external estimate of the total
stellar mass, :math:`\log_{10} M_\star = 10.65 \pm 0.15`, that the photometric
fit should account for. The stellar mass is already computed by the galapy
model at every proposed sample (it is one of the default derived quantities of
a :class:`~galapy.sampling.Results.Results` object), so the constraint is just
one extra Gaussian term — in :math:`\log_{10}`, since stellar-mass estimates
carry log-normal uncertainties — on top of the photometric likelihood.

There is no need to re-implement the photometric part: the built-in
:func:`~galapy.sampling.Run.loglikelihood` is an importable function honouring
the same contract, so the custom likelihood can simply call it and add the new
term. This automatically inherits all of the mandatory handling above, plus
the treatment of upper limits and of the noise model. The measured values are
read from ``state.data.aux``, so the same function serves any number of
objects, each with its own ``aux_data``:

.. code-block:: python

   # my_likelihoods.py
   import numpy
   from galapy.sampling.Run import loglikelihood as photometric_loglikelihood

   def mstar_loglikelihood ( par, state, **kwargs ) :
       """Built-in photometric likelihood + external stellar-mass constraint,
       Gaussian in log10( Mstar ).

       Reads state.data.aux['logmstar'] and state.data.aux['logmstar_err'],
       the external estimate of log10( Mstar/Msun ) and its 1-sigma
       uncertainty in dex; a NaN estimate means no constraint.
       """

       # 1. photometric term: the built-in Gaussian likelihood. It sets the
       #    model parameters, applies the noise model, treats the upper
       #    limits according to method_uplims, and returns -inf for
       #    parameter sets the model rejects.
       llike = photometric_loglikelihood( par, state, **kwargs )
       if not numpy.isfinite( llike ) :
           return -numpy.inf

       # 2. stellar-mass term, skipped when the object has no estimate. The
       #    call above has already set the proposed parameters on the model,
       #    so it can be queried directly.
       logmstar_obs = state.data.aux['logmstar']
       logmstar_err = state.data.aux['logmstar_err']
       if numpy.isfinite( logmstar_obs ) :
           with numpy.errstate( all = 'ignore' ) :
               logM = numpy.log10( state.model.sfh.Mstar( state.model.age ) )
               chi  = ( logM - logmstar_obs ) / logmstar_err
               # normalised Gaussian density, like the photometric terms
               llike += -0.5 * ( chi * chi +
                                 numpy.log( 2 * numpy.pi * logmstar_err**2 ) )

       # 3. never return a non-finite value other than -inf
       return llike if numpy.isfinite( llike ) else -numpy.inf

The external estimate must be **independent** of the photometry being fitted.
A stellar mass derived from an SED fit to the same bands counts the same data
twice: the posterior becomes over-confident and the evidence is inflated.

The same composition pattern works for any external constraint that can be
written as a function of the model state — any quantity reachable from
``state.model`` can enter the extra term.

To instead change the *metric* itself (a Student-t distribution for outlier
resistance, a full covariance matrix, ...), the photometric part has to be
re-implemented: start from the source of
:func:`galapy.sampling.Run.loglikelihood`, which is deliberately the reference
implementation of the contract, and see
:func:`galapy.sampling.Statistics.gaussian_loglikelihood` for how the three
``method_uplims`` strategies handle non-detections.

Where to put the function
-------------------------

.. important::

   The likelihood **must live in a module that Python can import by name.**

When the sampling is parallelised, the likelihood is sent to the worker
processes by pickling it, and pickling a function stores a *reference* to it —
its module and qualified name — rather than its code. The worker then imports
that path to rebuild the function. Consequently the following **do not work**
in parallel runs:

* lambdas;
* functions defined inside another function (closures);
* functions defined directly in the parameter file — the parameter file is
  loaded by path as a throw-away module named ``hyper_parameters``, which a
  worker process cannot import.

galapy detects all three cases and emits a warning when the parameter file is
read, but it cannot detect every possibility, so the rule to follow is simply:
put the likelihood in a normal ``.py`` module that is either installed or
reachable through ``PYTHONPATH``, and import it in the parameter file.

Since ``PYTHONPATH`` is inherited by spawned workers, the simplest working
setup is

.. code-block:: console

   $ export PYTHONPATH=/path/to/my/module:$PYTHONPATH
   $ galapy-fit my_parameter_file.py

Wiring it in the parameter file
-------------------------------

In the sampler section of the parameter file generated by ``galapy-genparams``
you will find

.. code-block:: python

   loglikelihood = None

``None`` selects the built-in Gaussian likelihood. To use your own, import it
and **replace** that line (the parameter file is executed top to bottom, so a
``loglikelihood`` set anywhere above it would be overwritten):

.. code-block:: python

   from my_likelihoods import mstar_loglikelihood

   loglikelihood = mstar_loglikelihood

Assign the function — do **not** call it. The object's data go in
``aux_data``, in the observation block of the same file:

.. code-block:: python

   aux_data = { 'logmstar' : 10.65, 'logmstar_err' : 0.15 }

A :func:`functools.partial` of an importable function is also accepted (it is
pickled by value, so it works in parallel runs too) and is convenient to fix
*settings* of the function, e.g. the number of degrees of freedom of a
Student-t. Do not use it for per-object data: the values it binds are not
recorded in the results files, and in a catalogue run the same values would
apply to every source.

Catalogue runs
--------------

In a catalogue parameter file (``galapy-genparams --catalogue``) every value
of ``aux_data`` holds **one entry per source** along its first axis, in the
order of the rows of ``fluxes``:

.. code-block:: python

   _data  = numpy.load( 'survey.npz' )
   fluxes = _data['fluxes']            # shape (N, M)
   ...
   aux_data = { 'logmstar'     : _data['logmstar'],       # shape (N,)
                'logmstar_err' : _data['logmstar_err'] }

Each source's likelihood then reads its own scalar from ``state.data.aux``.
Build ``aux_data`` from the same table as the fluxes (and ``run_id``), so that
rows cannot get out of step: galapy checks the length, not the order. Values
are taken by position, also from a :mod:`pandas` column. Sources without a
measurement get ``numpy.nan``.

When some sources carry the extra constraint and others do not, their fits use
different data: their evidences, best-fit log-likelihoods and goodness-of-fit
statistics should not be ranked against each other.

What galapy checks for you
--------------------------

When the parameter file is read, in the main process, so that mistakes
surface immediately instead of thousands of likelihood evaluations later:

* a :class:`TypeError` is raised if ``loglikelihood`` is neither ``None`` nor a
  callable, or if it cannot be called as ``loglikelihood(par, state)``;
* a warning is emitted if it does not accept ``**kwargs``;
* a warning is emitted if it looks unpicklable (lambda, closure, or defined in
  the parameter file itself);
* ``aux_data`` is checked: names, types of the values and, in a catalogue
  run, one entry per source.

Before sampling each object, a custom likelihood is evaluated once at the
centre of the prior: if it raises — e.g. because it reads an ``aux_data``
entry that the parameter file does not provide — the run stops with an error
naming the likelihood and the object, instead of failing inside the sampler's
worker processes.

Everything else — returning a scalar, returning ``-inf`` on rejection,
suppressing floating-point errors — is up to you.

Custom likelihoods and model comparison
---------------------------------------

There is **one likelihood per parameter file**. ``loglikelihood`` (and
``aux_data``) cannot be overridden per entry of the ``models`` list of a
catalogue parameter file, and attempting to do so raises a
:class:`ValueError`.

The reason is that the point of running several model variants on the same
source is to compare their evidences,

.. math::

   Z_k = \int \mathcal{L}_k(\theta)\, \pi_k(\theta)\, \mathrm{d}\theta ,

through the Bayes factor :math:`B_{12} = Z_1 / Z_2`. The ratio is a Bayes
factor only if both likelihoods are normalised probability densities of the
**same data**, with the same treatment of upper limits and in the same units.
Runs with and without an external constraint like the stellar-mass term above
(which is one extra *datum*) fitted different data and are never comparable.
Two different likelihood functions of the same data — a Gaussian and a
Student-t, say — can be compared, but then the ratio measures the error models
as much as the galaxy physics, often by a larger amount than the difference
between the models. Keeping the likelihood fixed across the variants of a
parameter file makes the Bayes factor a statement about the models only. If
you want to compare two likelihoods on fixed physics, run them from two
separate parameter files.

As a safety net, the results file records which likelihood produced it, as the
``module.qualified_name`` string of the callable used (a
:func:`functools.partial` wrapper is transparent here: the marker identifies
the wrapped function, while the bound values are not recorded):

.. code-block:: python

   >>> res.loglikelihood_name
   'my_likelihoods.mstar_loglikelihood'

and :func:`galapy.analysis.model_comparison.bayes_factor` warns when it is
handed two :class:`~galapy.sampling.Results.Results` objects whose markers
disagree, or that were fitted to different data (bands, fluxes, errors, upper
limits or ``aux_data``):

.. code-block:: python

   from galapy.analysis.model_comparison import bayes_factor, jeffreys_scale

   log_bf = bayes_factor( res1, res2 )   # warns if likelihoods or data differ
   print( jeffreys_scale( log_bf ) )

This catches the cross-parameter-file version of the mistake, which the
restriction on ``models`` cannot. The general workflow of model comparison is
described in :ref:`model_comparison`.

Performance
-----------

The likelihood is called in the innermost loop of the sampler, often millions
of times per run, and in a typical fit it is dominated by the SED computation
rather than by the metric. Still, avoid doing anything per call that could be
done once: no imports inside the function, no re-reading files, no allocating
large temporaries. Keep the arithmetic vectorised with :mod:`numpy`, and do not
draw random numbers: a stochastic likelihood breaks the assumptions of every
sampler galapy supports.
