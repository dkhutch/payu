#!/usr/bin/env python
#
"""
Tools for I/O with ncdf files.
"""


_version='1.0'
_author='J. Le Sommer, CNRS'


import os,time
import numpy as N
import Scientific.IO.NetCDF as CDF
import numarray as n

# set the default precision
dfloat = N.float32
 
vars_opa={\
          'T':'votemper',\
          'S':'vosaline',\
          'U':'vozocrtx',\
          'V':'vomecrty',\
          'W':'vovecrtz',\
          'ssh':'sossheig',\
          'eke':'voeke',\
          'U2':'vozocrtx_sqd',\
          'V2':'vomecrty_sqd',\
          'W2':'vovecrtz_sqd',\
          'ssh2':'sossheig_sqd',
          'een':'vovtdeen',\
          'ens':'vovtdens',\
          'efx':'vovtdefx',\
          'psi':'sobarstf'\
         }

dims_opa=['nav_lon','nav_lat','deptht','depthu','depthv','depthw']

def load_xy(filenam,var,xydom={'i_min':1,'i_max':182,'j_min':1,'j_max':149},itime=0,axis_t=True,is2D=False):
    """
    Return a numpy array of variable var in domain xydom. 
    """
    #
    j_min=xydom['j_min']
    j_max=xydom['j_max']
    i_min=xydom['i_min']
    i_max=xydom['i_max']
    #
    file=CDF.NetCDFFile(filenam)
    #
    if axis_t is True:
       if is2D:
          varout=N.array(file.variables[vars_opa[var]][itime,j_min-1:j_max-1,i_min-1:i_max-1],dtype=dfloat)
       else:
          varout=N.array(file.variables[vars_opa[var]][itime,...,j_min-1:j_max-1,i_min-1:i_max-1],dtype=dfloat)
    else:
       if is2D:
          varout=N.array(file.variables[vars_opa[var]][j_min-1:j_max-1,i_min-1:i_max-1],dtype=dfloat)
       else: 
          varout=N.array(file.variables[vars_opa[var]][...,j_min-1:j_max-1,i_min-1:i_max-1],dtype=dfloat)
    #
    file.close()
    #
    return varout


def load(filenam,var,itime=0,axis_t=True):
    """
    Return a numpy array of variable var.
    """
    #
    file=CDF.NetCDFFile(filenam)
    #
    if axis_t is True:
       varout=N.array(file.variables[var][itime,...],dtype=dfloat)
    else: 
       varout=N.array(file.variables[var][:],dtype=dfloat)
    #
    file.close()
    #
    return varout


class create_axes:
    """
    Create axes for function create_file.
    """
    def __init__(self,dom,hgrid='T',vgrid='T'):
	"""
	dom : a NEMO instance. 
	"""
        self.jpi=dom.jpi
        self.jpj=dom.jpj
        self.jpk=dom.jpk
        if hgrid=='T':
           self.navlon=dom.glamt
           self.navlat=dom.gphit
        elif hgrid=='f':
           self.navlon=dom.glamf
           self.navlat=dom.gphif
	elif hgrid=='U':
           self.navlon=dom.glamu
           self.navlat=dom.gphiv
        elif hgrid=='V':
           self.navlon=dom.glamv
           self.navlat=dom.gphiv
 	if vgrid=='T':
           self.depth=dom.depthT
        elif vgrid=='W':
           self.depth=dom.depthW


def save(filename,axdom,var,varname='var',axis='TZYX',att={'missing_value':1.E20}):
    """
    Save numpy array var in a netcdf file. 
    """
    create_file(filename,axdom)
    create_var(filename,varname,axis,att)

    if axis[0]=='T':
       append_var(filename,varname,var)# a modifier pour plusieurs pas de temps.
    else: 
       fill_var(filename,varname,var)
    tag_file(filename,'Julien Le Sommer, LEGI/CNRS.')
 

def create_file_from(ifilename,ofilename,get_global_att=False):
    """
    Create a netcdf file ofile with same dimensions,nav_lon,navlat as ifile.
    """
    if os.path.isfile(ofilename):
       print 'The output file already exists.'
       return
    else:
       ifile = CDF.NetCDFFile(ifilename,'r')
       ofile = CDF.NetCDFFile(ofilename,'a')
    # get dimensions
    for dim in ifile.dimensions:
        dimval=ifile.dimensions[dim]
        if dim=='time_counter':
           odim='t'
        elif 'depth' in dim:
           odim='z'
        else:
           odim=dim
        ofile.createDimension(odim,dimval)
    # get variables
    for var in ifile.variables:
        if var in dims_opa:
           varval=ifile.variables[var]
           vtype=varval.typecode()
           if 'depth' in var:
               vdims=('z',)
           else:
               vdims=('y','x')
           ofile.createVariable(var,vtype,vdims) # create  
           ofile.variables[var][:]=varval[:] # set value
           for att in dir(ifile.variables[var]):
               if att not in ['assignValue', 'getValue', 'typecode']:
                  attval=getattr(varval,att)
                  setattr(ofile.variables[var],att,attval)
    # get global attributes
    #
    if get_global_att:
       for att in dir(ifile):
           if att not in ['close', 'createDimension', 'createVariable', 'flush', 'sync']:
              attval=getattr(ifile,att)
              setattr(ofile,att,attval)
    ifile.close()
    ofile.close()

def create_file(filename,axdom):
    """
    Create a netcdf file with axes axdom.
    """
    if os.path.isfile(filename):
       print 'This file already exists.'
       return
    else:
       file = CDF.NetCDFFile(filename,'a')
    # create dimensions 
    xname = 'x'
    xsize = axdom.jpi 
    yname = 'y'
    ysize = axdom.jpj
    zname = 'z'
    zsize = axdom.jpk
    tname = 't'
    tsize = None 
    file.createDimension(xname,xsize)
    file.createDimension(yname,ysize)
    file.createDimension(zname,zsize) 
    file.createDimension(tname,tsize)
    
    # create variables 
    YX = ('y','x') 
    Z = ('z',)

    navlon = file.createVariable('nav_lon','f', YX) 
    setattr(navlon,'units' ,"degrees_east")     
    setattr(navlon,'long_name',"Longitude")
    navlon[:]=n.array(axdom.navlon)

    navlat = file.createVariable('nav_lat','f', YX) 
    setattr(navlat,'units' ,"degrees_north")
    setattr(navlat,'long_name',"Latitude")
    navlat[:]=n.array(axdom.navlat)

    depth = file.createVariable('depth','f', Z)
    setattr(depth,'units','m')
    setattr(depth,'long_name','Vertical Levels')
    depth[:]=n.array(axdom.depth)

    file.close() 

def create_var(filename,varname='var',axis='TZYX',atts={'missing_value':1.E20}):
    """
    Create a new variable in netcdf file filename with attributes att.

    input : 
	atts : python dictionnary	
    """
    if not(os.path.isfile(filename)):
       print 'This file doesn\'t exist.'
       return
    else:
       file = CDF.NetCDFFile(filename,'a')

#    if axis=='TZYX': 
#       dims=('t','z','y','x')
#    elif axis=='TYX':
#       dims=('t','y','x')
#    elif axis=='ZYX':
#       dims=('z','y','x')
#    elif axis=='YX':
#       dims=('y','x')
#
#    var=file.createVariable(varname,'f',dims)
#
#    for att in ['units','missing_value','valid_min','valid_max','long_name','short_name']:
#	try:
#	    attvar=atts[att]
#	except:
#	    attvar=None
#        if not(attvar is None):
#           setattr(var,att,attvar)
    _create_var(file,varname,axis,atts)
    file.close() 

def _create_var(file,varname,axis,atts={'missing_value':1.E20}):
    """
    Create a new variable in netcdf file filename with attributes att.

    input :
        atts : dictionnary
        file : a ncdf file object
    method : 
        the ncfile is already opened...
    """
    if axis=='TZYX':
       dims=('t','z','y','x')
    elif axis=='TYX':
       dims=('t','y','x')
    elif axis=='ZYX':
       dims=('z','y','x')
    elif axis=='YX':
       dims=('y','x')

    var=file.createVariable(varname,'f',dims)

    for att in ['units','missing_value','valid_min','valid_max','long_name','short_name']:
        try:
            attvar=atts[att]
        except:
            attvar=None
        if not(attvar is None):
           setattr(var,att,attvar)



def fill_var(filename,varname,var):
    """
    Fill variable varname in netcdf file filename.
    """
    if not(os.path.isfile(filename)):
       print 'This file doesn\'t exist.'
       return
    else:
       file = CDF.NetCDFFile(filename,'a')

    ncvar=file.variables[varname]
    ncvar[:]=n.array(var)
    file.close()



def append_var(filename,varname,var):   
    """
    Append a new slab of variable varname in netcdf file filename.
    """
    if not(os.path.isfile(filename)):
       print 'This file doesn\'t exist.'
       return
    else:
       file = CDF.NetCDFFile(filename,'a')

    ncvar=file.variables[varname]
    try:
       ncvar[ncvar.shape[0]]=n.array(var)
    except:
       ncvar[0]=n.array(var)
    file.close()

def append_vars(filename,varnames,vars):
    """
    Append a new slab of variables varnames in netcdf file filename.
    """
    if not(os.path.isfile(filename)):
       print 'This file doesn\'t exist.'
       return
    else:
       file = CDF.NetCDFFile(filename,'a')
    # a fix to get the right slab index...
    vartest = file.variables[varnames[0]]
    nt = vartest.shape[0]
    #
    for varname,var in zip(varnames,vars):
        ncvar=file.variables[varname]
        try:
           ncvar[nt]=n.array(var)
        except:
           ncvar[0]=n.array(var)
    file.close()

def _fill_var_slice(file,varname,var,i):
    """
    Append a new slab of variable varname in netcdf file filename.

    method : the ncfile is already opened
    """
    ncvar=file.variables[varname]
    ncvar[i]=n.array(var)


def get_attr(filename,varname):
    """
    Return a dictionnary with some attributes of var in filenam.
    """
    if not(os.path.isfile(filename)):
       print 'This file doesn\'t exist.'
       return
    else:
       file = CDF.NetCDFFile(filename,'a')
    #
    attdict={}
    ncval=file.variables[varname]
    for att in dir(ncval):
        if att not in ['assignValue', 'getValue', 'typecode']:
           attval=getattr(ncval,att)
           attdict[att]=attval 
    return attdict


def tag_std(filename,author="J. Le Sommer, CNRS"):
    """
    Set some global attributes to ncdf file filename. 
    """
    attdict={'file_name':filename,'history':time.asctime(),'author':author}
    tag_file(filename,attdict)

def tag_file(filename,attdict):
    """
    Set some global attributes to ncdf file filename.
    """
    if not(os.path.isfile(filename)):
       print 'This file doesn\'t exist.'
       return
    else:
       file = CDF.NetCDFFile(filename,'a')
    #	
    for att in attdict:
        setattr(file,att,attdict[att])
    #
    file.close()


