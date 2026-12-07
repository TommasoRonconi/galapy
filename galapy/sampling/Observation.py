import numpy
from collections.abc import Mapping, MutableMapping, Sequence
from galapy.PhotometricSystem import PMS

# Largest integer that survives the round trip through HDF5 (int64).
_INT64_MIN, _INT64_MAX = numpy.iinfo( numpy.int64 ).min, numpy.iinfo( numpy.int64 ).max

def check_aux_key ( key ) :
    """Validate the name of an auxiliary-data entry.

    Names must be valid Python identifiers: besides reading naturally as
    ``state.data.aux['logmstar']``, this excludes the characters the HDF5
    writer cannot store as a plain name (``/`` would create nested groups,
    ``.`` and NUL are rejected by h5py).
    """
    if not isinstance( key, str ) :
        raise TypeError(
            f'aux_data keys must be strings, got {key!r} of type '
            f'"{type(key).__name__}".'
        )
    if not key.isidentifier() :
        raise ValueError(
            f'aux_data key {key!r} is not a valid name: use letters, digits '
            'and underscores only, not starting with a digit.'
        )
    return key

def canonical_aux_value ( key, value ) :
    """Return the value of an auxiliary-data entry in a canonical type.

    Allowed values are numbers, booleans, strings and arrays of numbers or
    booleans. Numpy scalars and 0-d arrays are converted to the equivalent
    Python scalar and arrays are copied, so that what the likelihood sees
    during the fit is exactly what is written to, and read back from, the
    results file.

    Raises
    ------
    TypeError
        For any other type (``None``, dictionaries, object or string arrays).
    ValueError
        For the string ``'none'`` (read back as ``None`` from HDF5) and for
        integers that do not fit in 64 bits.
    """
    if isinstance( value, bytes ) :
        value = value.decode()
    if isinstance( value, numpy.ndarray ) and value.ndim == 0 :
        value = value[()]
    if isinstance( value, numpy.generic ) :
        value = value.item()
        if isinstance( value, bytes ) :
            value = value.decode()

    if isinstance( value, bool ) :
        return value
    if isinstance( value, int ) :
        if not ( _INT64_MIN <= value <= _INT64_MAX ) :
            raise ValueError(
                f'aux_data[{key!r}] = {value} does not fit in a 64-bit integer.'
            )
        return value
    if isinstance( value, float ) :
        return value
    if isinstance( value, str ) :
        if value == 'none' :
            raise ValueError(
                f"aux_data[{key!r}] is the string 'none', which galapy's HDF5 "
                'reader turns into None: use NaN to flag a missing value.'
            )
        return value
    if isinstance( value, ( list, tuple, numpy.ndarray ) ) :
        arr = numpy.array( value )   # always a copy
        if arr.dtype.kind not in 'biuf' :
            raise TypeError(
                f'aux_data[{key!r}] is an array of dtype "{arr.dtype}": only '
                'arrays of numbers or booleans are allowed.'
            )
        return arr
    raise TypeError(
        f'aux_data[{key!r}] has type "{type(value).__name__}": allowed values '
        'are numbers, booleans, strings and arrays of numbers or booleans '
        '(use NaN to flag a missing value).'
    )

def canonical_aux ( aux ) :
    """Validate a mapping of auxiliary data and return a canonical copy."""
    if aux is None :
        return {}
    if not isinstance( aux, Mapping ) :
        raise TypeError(
            'aux_data must be a dictionary mapping names to values, got an '
            f'object of type "{type(aux).__name__}".'
        )
    return { check_aux_key( k ) : canonical_aux_value( k, v )
             for k, v in aux.items() }

def canonical_uplims ( uplims ) :
    """Validate the upper-limit flags and return them as a boolean array.

    Booleans are returned as they are; integers or floats are accepted only if
    every value is 0 or 1. Anything else raises: an integer array used as a
    mask would silently act as a list of indices instead (``~1 == -2``).
    """
    arr = numpy.asarray( uplims )
    if arr.dtype.kind == 'b' :
        return arr
    if arr.dtype.kind in 'iuf' and numpy.all( ( arr == 0 ) | ( arr == 1 ) ) :
        return arr.astype( bool )
    raise ValueError(
        'uplims must contain booleans (True = upper limit), or the integers '
        f'0 and 1; got values of dtype "{arr.dtype}"'
        + ( f': {numpy.unique( arr ).tolist()}.'
            if arr.dtype.kind in 'iuf' else '.' )
    )

class Observation () :
    
    def __init__ ( self, bands, fluxes, errors, uplims, pms, aux = None ) :
        """ Class for managing photometric observations of galaxies.
        It builds the photometric system from arguments and stores the 
        observational data in ordered numpy arrays. The order is set
        by the photometric system chosen. By construction, it follows
        the pivot wavelengths of the transmission filters provided.
        
        Parameters
        ----------
        bands : array-like
          sequence of strings containing the name of the bandpass 
          filters associated to the obseved dataset

        fluxes : array-like
          sequence of fluxes (or upper limits) measured
          in each of the bandpass filters listed in argument `bands`

        errors : array-like
          sequence of errors associated to the fluxes (or upper limits)
          listed in argument `fluxes`

        uplims : array-like
          sequence of booleans identifying whether the values listed 
          in argument `fluxes` should be considered non-detection (`True`)
          or a detection (`False`)
          (the integers 1 and 0 are also accepted and converted to booleans)

        pms : galapy.PhotometricSystem.PMS
          instance of type ``galapy.PhotometricSystem.PMS`` with 
          the collection of bandpass transmissions producing the 
          integrated fluxes for the observation (same as listed in
          argument ``bands``)

        aux : dict or None
          (Optional) auxiliary data of the object, beyond photometry, for a
          custom likelihood to use (e.g. an external stellar-mass estimate):
          a dictionary mapping names (valid Python identifiers) to numbers,
          booleans, strings or arrays of numbers/booleans. Use NaN to flag a
          missing value. Stored as ``self.aux`` and saved with the
          observation in the results files. Arrays are stored as given: unlike
          the fluxes they are NOT re-ordered to the order of the photometric
          system (``self.pms.keys``), so a per-band array must already follow
          that order.
        """

        if not isinstance( pms, PMS ) :
            try :
                self.pms = PMS( *bands )
            except Exception as err :
                print(
                    'Not possible to deduce the photometric system '
                    'from the list of bands provided. Exited with exception: '
                    f'{err:s}' )
                raise
            else :
                raise RuntimeError(
                    'pms argument must be an instance of type ``galapy.PhotometricSystem.PMS``'
                )
        self.pms = pms
            
        if any( [ len( lst ) != len( self.pms ) 
                  for lst in [ bands, fluxes, errors, uplims ] ] ) :
            raise ValueError( 'All arguments should have the same length.' )
        
        # create temporary data dictionary to iterate by-key in the order provided by the pms object
        data = { k : v for k, v in zip( bands, zip( fluxes, errors, uplims ) ) }
        
        # store internally the dataset with the same order
        # of the bands defined in the photometric system
        self.fluxes = numpy.asarray( [ data[k][0] for k in self.pms.keys ] )
        self.errors = numpy.asarray( [ data[k][1] for k in self.pms.keys ] )
        self.uplims = canonical_uplims( [ data[k][2] for k in self.pms.keys ] )

        # auxiliary data (validated and copied)
        self.aux = canonical_aux( aux )

    def dump ( self ) :
        ret = dict(
            bands  = '|'.join(self.pms.keys),
            fluxes = self.fluxes,
            errors = self.errors,
            uplims = self.uplims,
            pms_kwargs = self.pms.dump(),
        )
        # kept for backward compatibility (version<=v0.6.2): written only when
        # present, so that files without auxiliary data stay readable by
        # versions that pass every key of this dictionary to ``__init__``.
        if self.aux :
            ret['aux'] = { k : ( v.copy() if isinstance( v, numpy.ndarray ) else v )
                           for k, v in self.aux.items() }
        return ret

    @classmethod
    def load ( cls, dictionary ) :
        # ensure deep-copy
        dictionary = dict( dictionary )
        return cls(  
            dictionary.pop('bands').split('|'),
            pms = PMS.load( dictionary.pop( 'pms_kwargs' ) ),
            **dictionary
        )
