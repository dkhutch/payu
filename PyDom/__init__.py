#!/usr/bin/env python
#=======================================================================
#                        General Documentation

"""Utilities for Physical Diagnostics of Ocean Model outputs.

   Some useful online help commands for the package:
   * help(PyDom):  Help for the package.  A list of all modules in 
     this package is found in the "Package Contents" section of the 
     help output.
   * help(PyDom.M):  Details of each module "M", where "M" is the 
     module's name.  
"""
#-----------------------------------------------------------------------
#                       Additional Documentation
#
# Modification History:
# - Oct 2007:  Original by Julien Le Sommer, LEGI/CNRS
#
# Notes:
# - Written for Python 2.3, tested with Python 2.4
#
# Copyright (c) 2007 by Julien Le Sommer. For licensing, distribution 
# conditions, contact information, and additional documentation see
# the URL http://www.legi.hmg.inpg.fr/~lesommer/PyDom/doc/.
#=======================================================================



#---------------- Module General Import and Declarations ---------------

#- Set module version to package version:

#import package_version
#__version__ = package_version.version
#__author__  = package_version.author
#__date__    = package_version.date
#del package_version


#- If you're importing this module in testing mode, or you're running
#  pydoc on this module via the command line, import user-specific
#  settings to make sure any non-standard libraries are found:

import os, sys
if (__name__ == "__main__") or \
   ("pydoc" in os.path.basename(sys.argv[0])):
    import user
del os, sys

#- Import numerical array formats 

import numpy
#import numarray

#- Import scientific librairies

import scipy
#import Scientific

#- Set the path to PyDom datasets

import user
path2data=user.home+'/data/'
path2orca=path2data+'ORCA/'
del user

#- Set default internal precision of numpy arrays

dfloat = numpy.float32

#- Set some mathematical constant and physical parameters 

grav = 9.81 # acceleration due to gravity
omega = 7.292115083046061e-5 # earth rotation rate
rau0     = 1020 # volumic mass of reference (kg/m3)

deg2rad = numpy.pi/180
c2pi=2.*numpy.pi


#- List of modules in package:

__all__ = [ "gridutils" \
          , "plotutils" \
          , "timeutils" \
          , "miscutils" \
          , "pvutils" \
          , "isotools" \
          , "ncio" \
          , "eos"] 

# ===== end file =====
