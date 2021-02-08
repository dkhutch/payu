#!/usr/bin/env python 
from distutils.core import setup

#- Set module version to package version:

#import package_version
#__version__ = package_version.version
#__author__  = package_version.author
#__date__    = package_version.date
#__url__     = package_version.url
#__description__ = package_version.description
#del package_version

__version__ = 'X'
__author__ = 'X'
__url__ = 'X'
__description__ = 'X'

#- Call distutils.core.setup

setup(name='PyDom',
      version=__version__,
      author=__author__,
      url=__url__,
      description=__description__,
      py_modules = [ "gridutils" \
                   , "plotutils" \
                   , "timeutils" \
                   , "miscutils" \
                   , "pvutils" \
                   , "isotools" \
                   , "ncio" \
                   , "eos"]
     )
