########################################################################################

import numpy

########################################################################################

from galapy import AGN_core
# from galapy.internal.abc import Model

########################################################################################

def _copy_params ( params ) :
    return { k : dict( v ) if isinstance( v, dict ) else v for k, v in params.items() }

class AGN () :

    def __init__ (
            self, lgrid, model = 'Panchromatic',
            **kwargs
    ) :

        if model in { 'Fritz2006', 'Panchromatic' } :
            self.model = model
        else :
            raise RuntimeError(
                f'Requested model "{model}" not available. ' +
                'Available models are "Fritz2006" and "Panchromatic"'
            )
        try :
            self.core = getattr( AGN_core, self.model )( lgrid, **kwargs )
        except :
            raise
        self.params = _copy_params( self.core.params )
        self.params['model'] = self.model

    @property
    def options ( self ) :
        """Constructor options of the model that are not parameters"""
        return dict( self.core.options )

    def set_parameters ( self, **kwargs ) :
        ret = self.core.set_parameters( **kwargs )
        self.params.update( _copy_params( self.core.params ) )
        return ret

    def emission ( self, *args, **kwargs ) :
        return self.core.emission( *args, **kwargs )

    def __call__ ( self, *args, **kwargs ) :
        return self.core.__call__( *args, **kwargs )
        

########################################################################################
