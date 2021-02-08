#!/usr/bin/env python
#
"""
Miscellaneous utilitaries...
"""

_version='1.1'
_author='J. Le Sommer, CNRS'

import numpy,numarray,scipy

def shift(l, offset): # see F90  cshift with offset=-offset
  offset %= len(l)
  return numpy.concatenate((l[offset:], l[:offset]))

def ma_mask_gt(tab,lim=1.E20):
    lim = numpy.abs(lim)*0.999
    return numpy.core.ma.masked_outside(tab,-lim,lim)

def mask_gt(tab,lim=1.E20,mval=1.E20):
    lim = numpy.abs(lim)
    tab[numpy.where(numpy.abs(tab)>=lim)]=mval

def roll(y,shift,axis):
    """Roll the elements in the array by 'shift' positions along the given
 axis."""
    from numpy import asanyarray,concatenate,arange
    y = asanyarray(y)
    n = y.shape[axis]
    shift %= n # does the right thing for negative shifts, too
    return y.take(concatenate((arange(shift,n),arange(shift))), axis)


def sequence(min=0.0, max=1.0, inc=1.0, type=numarray.Float):
    return numarray.arrayrange(min, max + inc/2.0, inc, type)

class Grid2D:
    def __init__(self,
                 xmin=0, xmax=1, dx=0.5,
                 zmin=0, zmax=1, dz=0.5):
        # cordinates in each space direction
        self.xcoor = sequence(xmin, xmax, dx)
        self.zcoor = sequence(zmin, zmax, dz)

        # store for convenience
        self.dx = dx; self.dz = dz
        self.nx = len(self.xcoor); self.nz = len(self.zcoor)

        # make two-dim. versions of the coordinate arrays
        self.xcoorv = numpy.resize(self.xcoor,(len(self.xcoor),1))
        self.zcoorv = numpy.resize(self.zcoor,(1,len(self.zcoor)))

        # strech coordinate arrays
        self.xcoort = numpy.zeros((len(self.xcoor),len(self.zcoor)))
        self.zcoort = numpy.zeros((len(self.xcoor),len(self.zcoor)))
        for ji in xrange(len(self.xcoor)):
            self.zcoort[ji,:] = self.zcoor
        for jk in xrange(len(self.zcoor)):
            self.xcoort[:,jk] = self.xcoor

    def scalar_eval(self, f):
        """Evaluate a scalar function f at each grid point."""
        return scipy.vectorize(f)(self.xcoorv, self.zcoorv)

def nan_to_zero(gz,max_val=1E20):
    """."""
    cgz = numpy.nan_to_num(gz)
    cgz[numpy.where(numpy.abs(cgz)>=max_val)]=0
    return cgz

