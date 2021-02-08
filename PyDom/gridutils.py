#!/usr/bin/env python
#=======================================================================
#                        General Documentation

"""Main module define the grid extraction class and related tools.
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


#- Future improvement and additional development 

__dev__="""
      - a major bug in div2D has been fixed...
      - there is a bug in some grid swapping routines (bc : m_* are unweighted).  
      - need a bug fix in lamVstag, dotC, crossC, crossC2 (same as previous item...)
      - optimization : self.mu_vol = self.umask * self.u_vol, etc...
      - write extraction subgrid OPA_C_Grid
      - include projection tools in the main class 
     """

#- If you're importing this module in testing mode, or you're running 
#  pydoc on this module via the command line, import user-specific 
#  settings to make sure any non-standard libraries are found:

import os, sys
if (__name__ == "__main__") or \
   ("pydoc" in os.path.basename(sys.argv[0])):
    import user
del os, sys

#- Import external modules
 
import numpy as N
import Scientific.IO.NetCDF as CDF

#- Import PyDom modules and variables

from PyDom import eos
from PyDom import dfloat  
from PyDom import path2data,path2orca
from PyDom import grav


#-------------------------  OPA_C_Grid Class ---------------------------
class OPA_C_Grid:
    """
    Define generic tools on a xy-subgrid (C-grid).
    This includes : 
      - grid definition,
      - masks definition, 
      - grid operators, 
      - vector operators, 
      - differential operators.
    """   
    def __init__(self,config='ORCA2',xydom=None,dfloat=dfloat):
        """Set the arrays."""
        #
        self.config = config
        self.dfloat = dfloat
        self._set_up_config()
        self._get_tmask_method = 'from_fileT'# or 'from_mbathy'
 
	# full domain as default :
	if self.config=='ORCA2' and xydom is None:
	   xydom = {'i_min':1,'i_max':182,'j_min':1,'j_max':149}
	elif self.config=='ORCA025' and xydom is None:
           xydom = {'i_min':1,'i_max':1442,'j_min':1,'j_max':1021}
        elif self.config=='NATL025'  and xydom is None:
           xydom = {'i_min':1,'i_max':486,'j_min':1,'j_max':529}

        # set domain boundaries
        self.ijdom = xydom
        self.i_min=xydom['i_min']
        self.i_max=xydom['i_max']
        self.j_min=xydom['j_min']
        self.j_max=xydom['j_max']
        self.jpi=self.i_max-self.i_min
        self.jpj=self.j_max-self.j_min

        # get various arrays
        self.get_Hgrid()
        self.get_Vgrid()
        self.get_masks(method=self._get_tmask_method)
        self.get_vol()


    def _set_up_config(self):
        """Set the conf dependent features."""
        #
        # this function should be modified in order
        # to include a new config, in addition 
        # get_Vgrid should be checked...
        #
        # ORCA2
        if self.config=='ORCA2':
            self._config_resolution = 2.
            self.coord_path = path2orca+'ORCA2_LIM/'
            self.coord_file = 'coordinates.nc'
            self.bathy_path = path2orca+'ORCA2_LIM/'
            self.bathy_file = 'bathy_level.nc'
            self.bathy_name = 'Bathy_level'
            self.fileT4bathy = path2orca+\
               'SEA8/SEA8_CU365_15010101_15011231_grid_T.nc'
            self._mval_fileT4bathy = 1E20
            self._getma_fileT4bathy = N.core.ma.masked_greater
        # ORCA025
        elif self.config=='ORCA025':
            self._config_resolution = 0.25
            self.coord_path = path2orca+'ORCA025/G70/'
            self.coord_file = 'ORCA025-G70_mesh_hgr.nc'
            self.zcoord_path = path2orca+'ORCA025/G70/'
            self.zcoord_file = 'ORCA025-G70_mesh_zgr.nc'
            self.bathy_path = path2orca+'ORCA025/G70/'
            self.bathy_file = 'ORCA025-G70_mesh_zgr.nc'
            self.bathy_name = 'mbathy'
            self.fileT4bathy = path2orca+\
               'ORCA025/G70/ORCA025-G70_y1999m08d03_gridT.nc'
            self._mval_fileT4bathy = 0.
            self._getma_fileT4bathy = N.core.ma.masked_equal
        # ORCA05
        elif self.config=='ORCA05':
            self._config_resolution = 0.5
            self.coord_path = path2orca+'ORCA05/G50/'
            self.coord_file = 'ORCA05-G50_mesh_hgr.nc'
            self.zcoord_path = path2orca+'ORCA05/G50/'
            self.zcoord_file = 'ORCA05-G50_mesh_zgr.nc'
            self.bathy_path = path2orca+'ORCA05/G50/'
            self.bathy_file = 'ORCA05-G50_mesh_zgr.nc'
            self.bathy_name = 'mbathy'
        # NATL025
        elif self.config=='NATL025':
            self._config_resolution = 0.25
            self.coord_path = path2orca+'NATL025/'
            self.coord_file = 'NATL4-B13_mesh.nc'
            self.zcoord_path = path2orca+'NATL025/'
            self.zcoord_file = 'NATL4-B13_mesh.nc'
            self.bathy_path = path2orca+'NATL025/'
            self.bathy_file = 'NATL4-B13_mesh.nc'
            self.bathy_name = 'mbathy'
            self.fileT4bathy = path2orca+\
               'NATL025/NATL4-B14/NATL4-B14-MEAN/0009/NATL4-B14_y0009_ANNUAL_gridT.nc'
            self._mval_fileT4bathy = 0.
            self._getma_fileT4bathy = N.core.ma.masked_equal
        else:
            print 'unknown configuration'


    #
    #  define grids
    #

    def get_Hgrid(self):
        """Provide the horizontal grid."""
        #
        coord=CDF.NetCDFFile(self.coord_path+self.coord_file)
        i_min=self.i_min
        i_max=self.i_max
        j_min=self.j_min
        j_max=self.j_max
        
        # grid T
        self.e1t  = N.array(coord.variables['e1t']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.e2t  = N.array(coord.variables['e2t']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.glamt= N.array(coord.variables['glamt']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.gphit= N.array(coord.variables['gphit']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        # grid f
        self.e1f  = N.array(coord.variables['e1f']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.e2f  = N.array(coord.variables['e2f']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.glamf= N.array(coord.variables['glamf']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.gphif= N.array(coord.variables['gphif']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        # grid U
        self.e1u  = N.array(coord.variables['e1u']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.e2u  = N.array(coord.variables['e2u']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.glamu= N.array(coord.variables['glamu']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.gphiu= N.array(coord.variables['gphiu']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        # grid V
        self.e1v  = N.array(coord.variables['e1v']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.e2v  = N.array(coord.variables['e2v']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.glamv= N.array(coord.variables['glamv']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
        self.gphiv= N.array(coord.variables['gphiv']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)

        coord.close()

    def get_Vgrid(self):
        """Get the vertical grid e3w_3D, e3t_3D."""
        #
        i_min=self.i_min
        i_max=self.i_max
        j_min=self.j_min
        j_max=self.j_max

        jpi=self.jpi
        jpj=self.jpj

        #
        if self.config=='ORCA2':
            self.depthT = N.array([4.999938, 15.00029, 25.00176, 35.00541, 45.01332,
                                  55.0295,65.06181, 75.12551, 85.25037, 95.49429,
                                  105.9699, 116.8962, 128.6979,142.1953,158.9606,
                                  181.9628, 216.6479, 272.4767, 364.303, 511.5348,
                                  732.2009, 1033.217,1405.698, 1830.885, 2289.768,
                                  2768.242, 3257.479,3752.442, 4250.401, 4749.913,
                                  5250.227],dtype=self.dfloat)
            self.depthW= N.array([1.971785e-09, 10.00002, 20.00083, 30.00322, 40.00864,
                                 50.02,60.04292, 70.08833, 80.17757, 90.35213, 100.6928,
                                 111.3567, 122.6488, 135.1597,150.0268, 169.416, 197.3678,
                                 241.1259, 312.7447, 429.7234,611.8891, 872.8738, 1211.588,
                                 1612.976, 2057.131, 2527.217, 3011.899,3504.455, 4001.159,
                                 4500.021, 5000],dtype=self.dfloat)
            self.jpk=len(self.depthT)
            jpk=self.jpk

            self.e3t=N.zeros(jpk,dtype=self.dfloat)
            self.e3t[0:jpk-1]+=self.depthW[1:jpk]-self.depthW[0:jpk-1] # d(i+1) - d(i)
            self.e3t[jpk-1]=self.e3t[jpk-2]
            self.e3u=self.e3t
            self.e3v=self.e3t

            self.e3t_3D=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
            for jk in xrange(jpk):
                self.e3t_3D[jk,:,:]=self.e3t[jk]

            self.depthT_3D=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
            for jk in xrange(jpk):
                self.depthT_3D[jk,:,:]=self.depthT[jk]

            self.e3w=N.zeros(jpk,dtype=self.dfloat)
            self.e3w[1:jpk]+=self.depthT[1:jpk]-self.depthT[0:jpk-1] # d(i) - d(i-1)
            self.e3w[0]=self.e3w[1]
            self.e3uw=self.e3w
            self.e3vw=self.e3w

            self.e3w_3D=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
            for jk in xrange(jpk):
                self.e3w_3D[jk,:,:]=self.e3w[jk]

            self.depthW_3D=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
            for jk in xrange(jpk):
                self.depthW_3D[jk,:,:]=self.depthW[jk]
            
        elif self.config=='ORCA025':


            zcoord=CDF.NetCDFFile(self.zcoord_path+self.zcoord_file)
            self.depthT = N.array(zcoord.variables['gdept']
                            [0,:,0,0],dtype=self.dfloat)
            self.depthW = N.array(zcoord.variables['gdepw']
                            [0,:,0,0],dtype=self.dfloat)
            self.e3w  = N.array(zcoord.variables['e3w']
                            [0,:,0,0],dtype=self.dfloat)
            self.e3t  = N.array(zcoord.variables['e3t']
                            [0,:,0,0],dtype=self.dfloat)
            self.e3w_3D = N.array(zcoord.variables['e3w_ps']
                            [0,:,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
            self.e3t_3D = N.array(zcoord.variables['e3t_ps']
                            [0,:,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)
            self.hdepw =  N.array(zcoord.variables['hdepw']
                            [0,0,j_min-1:j_max-1,i_min-1:i_max-1],dtype=self.dfloat)     
            #
            self.jpk=len(self.depthT)
            jpk=self.jpk
            # depth*_3D
            dzw =  N.roll(self.e3t_3D,1,axis=0);dzw[0,...] = 0
            self.depthW_3D=N.cumsum(dzw,axis=0)
            dzt =  self.e3w_3D.copy();dzt[0,...]/=2.
            self.depthT_3D=N.cumsum(dzt,axis=0)
            
        elif self.config=='NATL025': # may lack something...
            zcoord=CDF.NetCDFFile(self.zcoord_path+self.zcoord_file)
            self.depthT = N.array(zcoord.variables['gdept']
                            [0,:,0,0],dtype=self.dfloat)
            self.depthW = N.array(zcoord.variables['gdepw']
                            [0,:,0,0],dtype=self.dfloat)
            self.e3w  = N.array(zcoord.variables['e3w']
                            [0,:,0,0],dtype=self.dfloat)
            self.e3t  = N.array(zcoord.variables['e3t']
                            [0,:,0,0],dtype=self.dfloat)
            #
            self.jpk=len(self.depthT)
            jpk=self.jpk
            self.e3t_3D=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
            for jk in xrange(jpk):
                self.e3t_3D[jk,:,:]=self.e3t[jk]
            self.e3w_3D=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
            for jk in xrange(jpk):
                self.e3w_3D[jk,:,:]=self.e3w[jk]
            #      
            dzw =  N.roll(self.e3t_3D,1,axis=0);dzw[0,...] = 0
            self.depthW_3D=N.cumsum(dzw,axis=0)
            dzt =  self.e3w_3D.copy();dzt[0,...]/=2.
            self.depthT_3D=N.cumsum(dzt,axis=0)
            #      
        else:
            print 'unknown configuration' 

    def get_vol(self):
        """
        Compute array of volume volume. 
        """
        self.vw_vol=self.e3w_3D*self.stretch(self.e2u)*self.stretch(self.e1u)
        self.uw_vol=self.e3w_3D*self.stretch(self.e2v)*self.stretch(self.e1v)
        self.f_vol=self.e3t_3D*self.stretch(self.e2f)*self.stretch(self.e1f)
        self.t_vol=self.e3t_3D*self.stretch(self.e2t)*self.stretch(self.e1t)
        self.fw_vol=self.e3w_3D*self.stretch(self.e2f)*self.stretch(self.e1f)

        self.u_vol = self.e3t_3D*self.stretch(self.e2u)*self.stretch(self.e1u)
        self.v_vol = self.e3t_3D*self.stretch(self.e2v)*self.stretch(self.e1v)
        self.w_vol = self.e3w_3D*self.stretch(self.e2t)*self.stretch(self.e1t)         
        self.volume=N.sum(self.tmask*self.t_vol)

    def get_surf(self):
        """
        Compute array surfaces.
        """
        self.vw_surf = self.e2u*self.e1u
        self.uw_surf = self.e2v*self.e1v
        self.f_surf = self.e2f*self.e1f
        self.t_surf = self.e2t*self.e1t
        self.volume=N.sum(N.sum(self.tmask*self.t_surf,axis=1),axis=1)


    #
    #   define masks and masking routines
    #

    def get_masks(self,method='fileT'):
        self.get_hmasks(method)
        self.get_vmasks()    

    def get_hmasks(self,method):
        """
        Get tmask,umask,vmask,fmask.

        Method  :   The ocean/land mask is computed from the basin bathy-
        metry in level (mbathy) which is defined or read in dommba.
        mbathy equals 0 over continental T-point, -n over the nth
        island T-point, and the number of ocean level over the ocean.

        At a given position (ji,jj,jk) the ocean/land mask is given by:
        
        t-point : 0. IF mbathy( ji ,jj) =< 0
                  1. IF mbathy( ji ,jj) >= jk
        u-point : 0. IF mbathy( ji ,jj)  or mbathy(ji+1, jj ) =< 0
                  1. IF mbathy( ji ,jj) and mbathy(ji+1, jj ) >= jk.
        v-point : 0. IF mbathy( ji ,jj)  or mbathy( ji ,jj+1) =< 0
                  1. IF mbathy( ji ,jj) and mbathy( ji ,jj+1) >= jk.
        f-point : 0. IF mbathy( ji ,jj)  or mbathy( ji ,jj+1)
                        or mbathy(ji+1,jj)  or mbathy(ji+1,jj+1) =< 0
                  1. IF mbathy( ji ,jj) and mbathy( ji ,jj+1)
                        and mbathy(ji+1,jj) and mbathy(ji+1,jj+1) >= jk.

        """
        #
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
        #
        i_min=self.i_min
        i_max=self.i_max
        j_min=self.j_min
        j_max=self.j_max
        #
        Tmask=N.zeros((jpk,jpj+1,jpi+1),dtype=self.dfloat)
        #
        # first method :
        if method=='from_mbathy':
           print ''
           print 'T-mask is computed from %s in %s' % (self.bathy_name,self.bathy_path)
           print ''
           #
           bathy=CDF.NetCDFFile(self.bathy_path+self.bathy_file)
           mbathy= N.array(bathy.variables[self.bathy_name][0,...,j_min-1:j_max,i_min-1:i_max],\
                           dtype=self.dfloat)
           bathy.close()
           #
           for jk in xrange(jpk):
              for jj in xrange(jpj+1):
                 for ji in xrange(jpi+1):
                    if mbathy[...,jj,ji]>jk:# should be checked 
                       Tmask[jk,jj,ji]=1

        # second method : 
        elif method=='from_fileT':
           mval=self._mval_fileT4bathy
           getma=self._getma_fileT4bathy
           #
           print ''
           print 'T-mask is computed from votemper in %s' % self.fileT4bathy 
           print ''
           #
           fileT=CDF.NetCDFFile(self.fileT4bathy)
           T=N.array(fileT.variables['votemper'][0,:,j_min-1:j_max,i_min-1:i_max],\
                           dtype=self.dfloat)
           fileT.close()
           Tmask[:,0:jpj,0:jpi] = \
                 N.array(1-getma(T[:,0:jpj,0:jpi],mval).mask,dtype=self.dfloat)  
           #Tmask = N.ones(T.shape,dtype=self.dfloat)
           #Tmask[N.where(T==mval)]=0.
                         
        #  
        self.tmask=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
        self.umask=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
        self.vmask=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
        self.fmask=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
        #              
        self.tmask[:]= Tmask[:,0:jpj,0:jpi]
        self.umask[:]= Tmask[:,0:jpj,0:jpi] * Tmask[:,0:jpj,1:jpi+1]
        self.vmask[:]= Tmask[:,0:jpj,0:jpi] * Tmask[:,1:jpj+1,0:jpi]
        self.fmask[:]= Tmask[:,0:jpj,0:jpi] * Tmask[:,0:jpj,1:jpi+1]\
                     * Tmask[:,1:jpj+1,0:jpi] * Tmask[:,1:jpj+1,1:jpi+1]
        
    def get_vmasks(self):
        """
        Get wmask,vwmask,uwmask,fwmask.

        """
	jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
	#
	tm=self.tmask
	#
	self.wmask= N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
        self.vwmask=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
        self.uwmask=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
	self.fwmask=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
	#
	self.wmask [1:jpk,:,:] = tm[0:jpk-1,:,:] * tm[1:jpk,:,:]
	self.vwmask[1:jpk,0:jpj-1,:] = tm[0:jpk-1,0:jpj-1,:]\
                                     * tm[1:jpk,0:jpj-1,:]\
                                     * tm[0:jpk-1,1:jpj+1,:]\
                                     * tm[1:jpk,1:jpj+1,:]
	self.uwmask[1:jpk,:,0:jpi-1] = tm[0:jpk-1,:,0:jpi-1]\
                                     * tm[1:jpk,:,0:jpi-1]\
                                     * tm[0:jpk-1,:,1:jpi+1]\
                                     * tm[1:jpk,:,1:jpi+1]
        self.fwmask[1:jpk,0:jpj-1,0:jpi-1] = \
                            self.vwmask[1:jpk,0:jpj-1,0:jpi-1]\
                          * self.vwmask[1:jpk,0:jpj-1,1:jpi]\
		          * self.uwmask[1:jpk,0:jpj-1,0:jpi-1]\
                          * self.uwmask[1:jpk,1:jpj,0:jpi-1]\
                          * self.fmask[0:jpk-1,0:jpj-1,0:jpi-1]\
                          * self.fmask[1:jpk,0:jpj-1,0:jpi-1]
 

    def set_mask(self,q,mask,msk_value=1E20):
        """
        Set a mask on an array.

        """
        #
	if N.core.ma.isMaskedArray(q):
	   q=N.array(q)
        a_msk=abs(mask-1)
        a_msk*=msk_value
        if len(mask.shape)==3:
            mq=q[...,:,:,:]*mask[:,:,:]
            mq[...,:,:,:]+=a_msk
        elif len(mask.shape)==2:
            mq=q[...,:,:]*mask[:,:]
            mq[...,:,:]+=a_msk
        #
        return mq

    def set_mask3U(self,vec,msk_value=1.E20):
        """Set u,v,w mask to vec components."""
        mvec0 = self.set_mask(vec[0],self.umask,msk_value)
        mvec1 = self.set_mask(vec[1],self.vmask,msk_value)
        mvec2 = self.set_mask(vec[2],self.wmask,msk_value)
        return mvec0,mvec1,mvec2

    def extend_mask(self,q,lim=(0.,0.,0.),msk_value=1E20,mask=None):
        """
        Extend a mask on the boundaries (vectorized implementation).

        input :
           q : array
           msk : initial mask
           lim=(mk,mj,mi): additional masked layers

        output :
           mq : masked numpy array 

        """
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
 	#
        if mask==None:
            msk=N.ones(q.shape,dtype=self.dfloat)
        else:
            msk=mask

	lim=(-lim[0],-lim[1],-lim[2])# suite a un erreur...
	#
	omsk=msk.copy()
	#
        # axe k 
	ek=lim[-3]
        axe='k'
        emsk=msk.copy()
	slim=N.int(N.sign(ek))
        for nlim in xrange(N.int(N.abs(ek))):
            nlim+=1
	    ilim=slim*nlim
	    emsk=self.setBC(emsk,axe,-slim,0.)
	    if slim>0:
	       omsk*=emsk[ilim:,:,:]   
	    else:
               omsk*=emsk[:ilim,:,:]  		
	# axe j
        ej=lim[-2]
        axe='j'
        emsk=msk.copy()
        slim=N.int(N.sign(ej))
        for nlim in xrange(N.int(N.abs(ej))):
            nlim+=1
            ilim=slim*nlim
            emsk=self.setBC(emsk,axe,-slim,0.)
            if slim>0:
               omsk*=emsk[:,ilim:,:]
            else:
               omsk*=emsk[:,:ilim,:]
        # axe i
        ei=lim[-1]
        axe='i'
        emsk=msk.copy()
        slim=N.int(N.sign(ei))
        for nlim in xrange(N.int(N.abs(ei))):
            nlim+=1
            ilim=slim*nlim
            emsk=self.setBC(emsk,axe,-slim,0.)
            if slim>0:
               omsk*=emsk[...,ilim:]
            else:
               omsk*=emsk[...,:ilim]
        #	
	mq=self.set_mask(q,omsk,msk_value)
	#
	return mq 


    def extend_mask_old(self,q,lim=(0.,0.,0.),msk_value=1E20,mask=None):
        """
        Extend a mask on the boundaries.
        (very slow... should be ported to FORTRAN !)

        input :
           q : array
           msk : initial mask
           lim=(mk,mj,mi): additional masked layers

        output :
           mq : masked array (actually not a MA.array...)

        """
        jpi=self.jpi
	jpj=self.jpj
	jpk=self.jpk
 
        # parameters
        if len(q.shape)>2:
            mk=lim[-3]
            sk=cmp(mk,0)
            tk=(sk-1)/2 # tk=0 if mk>0; tk=-1 if mk<0; tk=-1/2 otherwise
        mj=lim[-2]
        sj=cmp(mj,0)
        tj=(sj-1)/2
        mi=lim[-1]
        si=cmp(mi,0)
        ti=(si-1)/2
        #
        if mask==None:
            msk=N.ones(q.shape,dtype=self.dfloat)
        else:
            msk=mask
        #
        mq=q.copy()
        inv_msk=abs(msk-1)

        # outer boundaries
        if len(q.shape)>2:
            for jk in xrange(abs(mk)):
                mq[...,jk*sk+tk,:,:]=msk_value
        for jj in xrange(abs(mj)):
            mq[...,jj*sj+tj,:]=msk_value
        for ji in xrange(abs(mi)):
            mq[...,ji*si+ti]=msk_value

        # inner boundaries
        ind=inv_msk.nonzero() # indices where mask=0
        lind=len(ind[0])
        for point in xrange(lind):
            jj=ind[-2][point]
            test_j=((jj>=mj)and(jj<=jpj-1-mj))
            ji=ind[-1][point]
            test_i=((ji>=mi)and(ji<=jpi-1-mi))
            #
            if len(q.shape)>2:
                jk=ind[-3][point]
                test_k=((jk>=mk)and(jk<=jpk-1-mk))
                #
                if test_i and test_j and test_k:
                    for k in xrange(abs(mk)):
                        mq[...,jk+(k+1)*sk,jj,ji]=msk_value
                    for j in xrange(abs(mj)):
                        mq[...,jk,jj+(j+1)*sj,ji]=msk_value
                    for i in xrange(abs(mi)):
                        mq[...,jk,jj,ji+(i+1)*si]=msk_value
            #
            elif len(q.shape)==2 :
                if test_i and test_j:
                    for j in xrange(abs(mj)):
                        mq[jj+(j+1)*sj,ji]=msk_value
                    for i in xrange(abs(mi)):
                        mq[jj,ji+(i+1)*si]=msk_value

        return mq

    #
    #   Grid operators
    #

    def find_point(self,lat0=0.,lon0=0.,grid='T'):
        """Return the indices of a grid point near (lat0,lon0) ."""
        mod = lambda lon:N.mod(lon+180,360)-180
	mlon0 = mod(lon0)
        # 
	if grid=='T':
	   gphi=self.gphit
	   glam=self.glamt
        elif grid=='f':
           gphi=self.gphif
           glam=self.glamf
	else:
	   print 'not implemented for %s-grid yet.' % grid 
        #
        lat2D=gphi[:,:]
        lon2D=mod(glam[:,:])
        dh = self._config_resolution
	tab = N.sqrt((lat2D-lat0)**2.+(lon2D-mlon0)**2)
        tabmin = tab.min()
	if tabmin>dh:
	   print 'The point (%2d,%2d) is not in the domain.' % (lat0,lon0)
	   print '   -lat0 should be between %2d and %2d' % (lat2D.min(),lat2D.max())
	   print '   -lon0 should be between %2d and %2d' % (lon2D.min(),lon2D.max())
	   return
        else: 
           ajj,aii = N.where(tab==tabmin)
           return N.int(ajj),N.int(aii)

    def dist_points(self,jlat1=0.,ilon1=0.,jlat2=0.,ilon2=0.,grid='T'):
        """Return the distance between two points on a grid grid (unit:deg)."""
        mod = lambda lon:N.mod(lon+180,360)-180
        if grid=='T':
           gphi=self.gphit
           glam=self.glamt
        elif grid=='f':
           gphi=self.gphif
           glam=self.glamf
        else:
           print 'not implemented for %s-grid yet.' % grid
        lat2D=gphi[:,:]
        lon2D=mod(glam[:,:])
        #
        lat1=lat2D[jlat1,ilon1]
        lat2=lat2D[jlat2,ilon2]
        lon1=lon2D[jlat1,ilon1]
        lon2=lon2D[jlat2,ilon2]
        return N.sqrt((lat1-lat2)**2.+mod(lon1-lon2)**2)


    def spread(self,q,masked=False):
        """Return 3D array with columns q."""
        #
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
        #
        if masked:
           q_3D=N.core.ma.zeros((jpk,jpj,jpi),dtype=self.dfloat)
           mq=N.core.ma.masked_equal(q,1E20)
        else:
           q_3D=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
           mq=q
        for jk in xrange(jpk):
           q_3D[jk,:,:]=mq[jk]
        return q_3D

    def stretch(self,q):
	"""Return an 3D array with xy-slice=q."""
	#
	jpi=self.jpi
	jpj=self.jpj
	jpk=self.jpk
	#
        q_3D=N.zeros((jpk,jpj,jpi),dtype=self.dfloat)
        for jk in xrange(jpk):
            q_3D[jk,:,:]=q[:,:]
	#
	return q_3D

    def setBC(self,q,axis,lim,msk_value=1E20):
        """Extends an array to fit the initial grid."""
        BC_shape=N.array(q.shape,dtype=self.dfloat)
        if axis=='i':
            nax=-1
        elif axis=='j':
            nax=-2
        elif axis=='k':
            nax=-3
        #
        BC_shape[nax]=1
        BC=N.ones(BC_shape)*msk_value
        #
        if lim==-1:
            new_q=N.concatenate((q,BC),axis=nax)
        elif lim==1:
            new_q=N.concatenate((BC,q),axis=nax)
            #
        return new_q

    # finite differences and sums
    def d_i(self,q):
        """
        Return difference q(i+1)-q(i)
        """
        #
        jpi=self.jpi
        #
        di= q[...,1:jpi]-q[...,0:jpi-1]
        return di
	
    def a_d_i(self,qnm1):
        """
        Return the adjoint of d_i a point qnm1.
        """
        #
	a_p=self.setBC(qnm1,'i',1)
	a_m=-self.setBC(qnm1,'i',-1)
        a_di=a_p+a_m 
        return a_di

    def d_j(self,q):
        """
        Return difference q(j+1)-q(j)
        """
        #
        jpj=self.jpj
        #
        dj=q[...,1:jpj,:]-q[...,0:jpj-1,:]
        return dj

    def a_d_j(self,qnm1):
        """
        Return the adjoint of d_j a point qnm1.
        """
        #
        a_p=self.setBC(qnm1,'j',1)
        a_m=-self.setBC(qnm1,'j',-1)
        a_dj=a_p+a_m
        return a_dj


    def d_k(self,q):
        """
        Return difference q(k+1)-q(k)
        """
        #
        jpk=self.jpk
        #
        dk=q[...,1:jpk,:,:]-q[...,0:jpk-1,:,:]
        return dk*(-1.)

    def a_d_k(self,qnm1):
        """
        Return the adjoint of d_k a point qnm1.
        """
        #
        a_p=self.setBC(qnm1,'k',1)
        a_m=-self.setBC(qnm1,'k',-1)
        a_dk=(a_p+a_m)*(-1.)
        return a_dk


    def m_i(self,q):
        """
        Return the average of q(i+1) and q(i)
        """
        #
        jpi=self.jpi
        mi= q[...,1:jpi]+q[...,0:jpi-1]
        mi/=2.
        return mi

    def m_j(self,q):
        """
        Return the average of q(j+1) and q(j)
        """
        #
        jpj=self.jpj
        #
        mj=q[...,1:jpj,:]+q[...,0:jpj-1,:]
        mj/=2.
        return mj

    def m_k(self,q):
        """
        Return the average of q(k+1) and q(k)
        """
        #
        jpk=self.jpk
        #
	try:
           mk=q[...,1:jpk,:,:]+q[...,0:jpk-1,:,:]
	except:
 	   mk=q[1:jpk,:,:]+q[0:jpk-1,:,:]
        mk/=2.
        return mk

    #
    # grid swapping routines
    #

    # old (need a bug fix for irregular grids)

    def gridT_2_gridfw(self,q):
        """
        Interpolate a T-grid variable on the fw-grid.
        """
        #
        print 'gridT_2_gridfw needs a bug fix.'
        #
        new_q=self.setBC(self.m_k(self.setBC(self.m_j(\
              self.setBC(self.m_i(q),'i',-1)),'j',-1)),'k',1)
        mq=self.set_mask(new_q,self.fwmask)
        return mq

    def gridfw_2_gridT(self,q):
        """
        Interpolate a fw-grid variable on the T-grid.
        """
        #
        print 'gridfw_2_gridT needs a bug fix.'
        #
        new_q = self.setBC(self.m_k(self.setBC(self.m_j(\
                self.setBC(self.m_i(q),'i',1)),'j',1)),'k',-1)
        mq = self.set_mask(new_q,self.tmask)
        return mq

    def grid_2_grid_up_right(self,q):
        new_q = self.setBC(self.m_k(self.setBC(self.m_j(\
                self.setBC(self.m_i(q),'i',-1)),'j',-1)),'k',1)
        return new_q

    def grid_2_grid_down_left(self,q):
        new_q = self.setBC(self.m_k(self.setBC(self.m_j(\
                self.setBC(self.m_i(q),'i',1)),'j',1)),'k',-1)
        return new_q

    def grid3U_2_grid3f(self,a):
        print 'grid3U_2_grid3f needs a bug fix.'
        u=a[0]
        v=a[1]
        w=a[2]
        #
        n_u=self.grid_2_grid_up_right(u)
        n_v=self.grid_2_grid_up_right(v)
        n_w=self.grid_2_grid_up_right(w)
        #
        m_u=self.set_mask(n_u,self.vwmask)
        m_v=self.set_mask(n_v,self.uwmask)
        m_w=self.set_mask(n_w,self.fmask)
        #
        return m_u,m_v,m_w

    def grid3f_2_grid3U(self,a):
        print 'grid3f_2_grid3U needs a bug fix.'
        u=a[0]
        v=a[1]
        w=a[2]
        #
        n_u=self.grid_2_grid_down_left(u)
        n_v=self.grid_2_grid_down_left(v)
        n_w=self.grid_2_grid_down_left(w)
        #
        m_u=self.set_mask(n_u,self.umask)
        m_v=self.set_mask(n_v,self.vmask)
        m_w=self.set_mask(n_w,self.wmask)
        #
        return m_u,m_v,m_w


    # new and ok 

    def gridUVW_2_gridT(self,V):
        """
 	Return V on grid T.

        input
         -V : U,V,W grid
        output :
         - T-grid**3

        """
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
        #
        u=V[0]
        mu=self.umask * self.u_vol
        v=V[1]
        mv=self.vmask * self.v_vol
        w=V[2]
        mw=self.wmask * self.w_vol
        #
        tabu=N.core.ma.masked_equal(0.*u,1)
        tabv=N.core.ma.masked_equal(0.*v,1)
        tabw=N.core.ma.masked_equal(0.*w,1)
        #
        tabu[:,:,1:jpi] = mu[:,:,0:jpi-1] * u[:,:,0:jpi-1]\
                        + mu[:,:,1:jpi] * u[:,:,1:jpi]
        tabu[:,:,1:jpi]/= mu[:,:,0:jpi-1] + mu[:,:,1:jpi]
        tabu[:,:,0]=u[:,:,0]
        #
        tabv[:,1:jpj,:] = mv[:,0:jpj-1,:] * v[:,0:jpj-1,:]\
                        + mv[:,1:jpj,:] * v[:,1:jpj,:]
        tabv[:,1:jpj,:]/= mv[:,0:jpj-1,:] + mv[:,1:jpj,:]
        tabv[:,0,:]=v[:,0,:]
        #
        tabw[0:jpk-1,:,:] = mw[0:jpk-1,:,:] * w[0:jpk-1,:,:]\
                          + mw[1:jpk,:,:] * w[1:jpk,:,:]
        tabw[0:jpk-1,:,:]/= mw[0:jpk-1,:,:] + mw[1:jpk,:,:]
        tabw[jpk-1,:,:] = w[jpk-1,:,:]

	return N.array(tabu),N.array(tabv),N.array(tabw)

    def gridW_2_gridT(self,varw):
        """Return varw (gridW) on gridT."""
        #
        jpk=self.jpk
        mw=self.wmask * self.w_vol
        tabt=N.core.ma.masked_equal(0.*varw,1)
        # valt(k) is valw(k)+valw(k+1) /2
        tabt[0:jpk-1,:,:] = mw[0:jpk-1,:,:] * varw[0:jpk-1,:,:]\
                          + mw[1:jpk,:,:]   * varw[1:jpk,:,:]
        tabt[0:jpk-1,:,:]/= mw[0:jpk-1,:,:] + mw[1:jpk,:,:]
        tabt[jpk-1,:,:] = varw[jpk-1,:,:]
        #
        return N.array(tabt)

    def gridT_2_gridW(self,vart):
        """Return vart (gridT) on gridW.""" 
        jpk=self.jpk
        mt = self.tmask * self.t_vol
        tabw=N.core.ma.masked_equal(0.*vart,1)
        # valw(k) is valt(k-1)+valt(k) /2
        tabw[1:jpk,:,:] = mt[0:jpk-1,:,:] * vart[0:jpk-1,:,:]\
                        + mt[1:jpk,:,:]   * vart[1:jpk,:,:]
        tabw[1:jpk,:,:]/= mt[0:jpk-1,:,:] + mt[0:jpk-1,:,:]
        tabw[0,:,:] = vart[0,:,:]
        return N.array(tabw)

    def gridT_2_gridU(self,vart):
        """Return vart (gridT) on gridU."""
        jpi=self.jpi
        mt = self.tmask * self.t_vol
        tabu=N.core.ma.masked_equal(0.*vart,1)
        # valu(i) is valt(i) + valt(i+1) / 2
        tabu[...,:,0:jpi-1] = mt[...,:,0:jpi-1]*vart[...,:,0:jpi-1]\
                             + mt[...,:,1:jpi]*vart[...,:,1:jpi]
        tabu[...,:,0:jpi-1]/= mt[...,:,0:jpi-1] + mt[...,:,1:jpi]
        #
        return N.array(tabu) 

    def gridT_2_gridV(self,vart):
        """Return vart (gridT) on gridV."""
        jpj=self.jpj
        mt = self.tmask * self.t_vol
        tabu=N.core.ma.masked_equal(0.*vart,1)
        # valv(j) is valt(j) + valt(j+1) / 2
        tabu[...,0:jpj-1,:] = mt[...,0:jpj-1,:]*vart[...,0:jpj-1,:]\
                             + mt[...,1:jpj,:]*vart[...,1:jpj,:]
        tabu[...,0:jpj-1,:]/= mt[...,0:jpj-1,:] + mt[...,1:jpj,:]
        #
        return N.array(tabu)

    #
    #   Vector operators
    #

    def normV(self,V,grid="3U"):
        """
        Wrapper for normV3U and normV3F.
        method : caution return u**2 !!!
        """
        if grid=="3U":
           return self.normV3U(V)
        if grid=="3f":
           return self.normV3f(V)

    def normV3U(self,V):
        """
        Return the norm of V. 

        input
         -V : U,V,W grid
	output : 
         -lam : T-grid
        """
	jpi=self.jpi
	jpj=self.jpj
	jpk=self.jpk
        #
  	u=V[0]
 	mu=self.umask*self.u_vol
 	v=V[1]
	mv=self.vmask*self.v_vol
 	w=V[2]
	mw=self.wmask*self.w_vol
	#	
	tabu=N.core.ma.masked_equal(0.*u,1)
	tabv=N.core.ma.masked_equal(0.*v,1)
	tabw=N.core.ma.masked_equal(0.*w,1)
	#
	tabu[:,:,1:jpi]=mu[:,:,0:jpi-1]*u[:,:,0:jpi-1]\
                        +mu[:,:,1:jpi]*u[:,:,1:jpi]
	tabu[:,:,1:jpi]/=mu[:,:,0:jpi-1]+mu[:,:,1:jpi]
        tabu[:,:,0]=u[:,:,0]
	#
	tabv[:,1:jpj,:]=mv[:,0:jpj-1,:]*v[:,0:jpj-1,:]\
                        +mv[:,1:jpj,:]*v[:,1:jpj,:]
	tabv[:,1:jpj,:]/=mv[:,0:jpj-1,:]+mv[:,1:jpj,:]
	tabv[:,0,:]=v[:,0,:]
	#
	tabw[0:jpk-1,:,:]=mw[0:jpk-1,:,:]*w[0:jpk-1,:,:]\
                          +mw[1:jpk,:,:]*w[1:jpk,:,:]
	tabw[0:jpk-1,:,:]/=mw[0:jpk-1,:,:]+mw[1:jpk,:,:]
	tabw[jpk-1,:,:]=w[jpk-1,:,:]
	#
	mN=tabu**2+tabv**2+tabw**2
	Nmask=N.array(1-mN.mask,dfloat)
        return self.set_mask(tabu**2+tabv**2+tabw**2,Nmask)

    def normV3f(self,V):
        """
        Return the norm of V.

        input
         -V : vw,uw,f grid
        output :
         -lam : T-grid
        """
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
        #
        u=V[0]
        mu=self.vwmask*self.vw_vol
        mtu = mu * u
        v=V[1]
        mv=self.uwmask*self.uw_vol
        mtv = mv * v
        w=V[2]
        mw=self.fmask*self.v_vol
        mtw = mw * w
        #
        tabu=N.core.ma.masked_equal(0.*u,1)
        tabv=N.core.ma.masked_equal(0.*v,1)
        tabw=N.core.ma.masked_equal(0.*w,1)
        # plan i : (j,k) + (j-1,k) + (j,k+1) + (j-1,k+1)
        tabu[0:jpk-1,1:jpj,:] = mtu[0:jpk-1,1:jpj,:]\
                              + mtu[0:jpk-1,0:jpj-1,:]\
                              + mtu[1:jpk,1:jpj,:]\
                              + mtu[1:jpk,0:jpj-1,:]
        tabu[0:jpk-1,1:jpj,:]/= mu[0:jpk-1,1:jpj,:]\
                              + mu[0:jpk-1,0:jpj-1,:]\
                              + mu[1:jpk,1:jpj,:]\
                              + mu[1:jpk,0:jpj-1,:] 
        tabu[jpk-1,1:jpj,:] = mtu[jpk-1,1:jpj,:]\
                            + mtu[jpk-1,0:jpj-1,:]
        tabu[jpk-1,1:jpj,:]/= mu[jpk-1,1:jpj,:]\
                            + mu[jpk-1,0:jpj-1,:]
        tabu[0:jpk-1,0,:]= mtu[0:jpk-1,0,:]\
                         + mtu[1:jpk,0,:]
        tabu[0:jpk-1,0,:]/= mu[0:jpk-1,0,:]\
                          + mu[1:jpk,0,:]

        # plan j : (i,k) + (i-1,k) + (i,k+1) + (i-1,k+1)
        tabv[0:jpk-1,:,1:jpi] = mtv[0:jpk-1,:,1:jpi]\
                              + mtv[0:jpk-1,:,0:jpi-1]\
                              + mtv[1:jpk,:,1:jpi]\
                              + mtv[1:jpk,:,0:jpi-1]
        tabv[0:jpk-1,:,1:jpi]/= mv[0:jpk-1,:,1:jpi]\
                              + mv[0:jpk-1,:,0:jpi-1]\
                              + mv[1:jpk,:,1:jpi]\
                              + mv[1:jpk,:,0:jpi-1]
        tabv[jpk-1,:,1:jpi] = mtv[jpk-1,:,1:jpi]\
                            + mtv[jpk-1,:,0:jpi-1]
        tabv[jpk-1,:,1:jpi]/= mv[jpk-1,:,1:jpi]\
                            + mv[jpk-1,:,0:jpi-1]
        tabv[0:jpk-1,:,0]= mtv[0:jpk-1,:,0]\
                         + mtv[1:jpk,:,0]
        tabv[0:jpk-1,:,0]/= mv[0:jpk-1,:,0]\
                          + mv[1:jpk,:,0]

        # plan k : (i,j) + (i-1,j) + (i,j-1) + (i-1,j-1)
        tabw[:,1:jpj,1:jpi] = mtw[:,1:jpj,1:jpi]\
                            + mtw[:,1:jpj,0:jpi-1]\
                            + mtw[:,0:jpj-1,1:jpi]\
                            + mtw[:,0:jpj-1,0:jpi-1]
        tabw[:,1:jpj,1:jpi]/= mw[:,1:jpj,1:jpi]\
                            + mw[:,1:jpj,0:jpi-1]\
                            + mw[:,0:jpj-1,1:jpi]\
                            + mw[:,0:jpj-1,0:jpi-1]
        tabw[:,0,1:jpi] = mtw[:,0,1:jpi]\
                        + mtw[:,0,0:jpi-1]
        tabw[:,0,1:jpi]/= mw[:,0,1:jpi]\
                        + mw[:,0,0:jpi-1]
        tabw[:,1:jpj,:] = mtw[:,1:jpj,:]\
                        + mtw[:,0:jpj-1,:]
        tabw[:,1:jpj,:]/= mw[:,1:jpj,:]\
                        + mw[:,0:jpj-1,:]
        #
        mN=tabu**2+tabv**2+tabw**2
        Nmask=N.array(1-mN.mask,dfloat)
        return self.set_mask(tabu**2+tabv**2+tabw**2,Nmask)


    def lamVnorm(self,lam,V):
	"""
	Return lambda * V.

	input 
	 -lam : T-grid
	 -V : U,V,W grid
	
	output 
	 -lamV : U,V,W grid 
	 
	""" 
	dim=len(V)
        jpi=self.jpi
        jpj=self.jpj
	#
        #lamx=self.m_i(lam)
	#lamy=self.m_j(lam)
        lamx=self.gridT_2_gridU(lam)
        lamy=self.gridT_2_gridV(lam)
	#
        lamVx=N.zeros(V[0].shape)
	lamVx[...,jpi-1]=lam[...,jpi-1]*V[0][...,jpi-1]
        lamVx[...,0:jpi-1]=lamx[...,0:jpi-1]*V[0][...,0:jpi-1]
        #
        lamVy=N.zeros(V[1].shape)
	lamVy[...,jpj-1,:]=lam[...,jpj-1,:]*V[1][...,jpj-1,:]
        lamVy[...,0:jpj-1,:]=lamy[...,0:jpj-1,:]*V[1][...,0:jpj-1,:]
	#
        if dim>= 3:
           jpk=self.jpk
           #lamz=self.m_k(lam)
           lamz = self.gridT_2_gridW(lam)
           lamVz=N.zeros(V[2].shape)
           lamVz[...,0,:,:]=lam[...,0,:,:]*V[2][...,0,:,:]
           lamVz[...,1:jpk-1,:,:]=lamz[...,0:jpk-2,:,:]*V[2][...,1:jpk-1,:,:]
           lamVz[...,jpk-1,:,:]=lam[...,jpk-1,:,:]*V[2][...,jpk-1,:,:]
	   #
	   return lamVx,lamVy,lamVz 	
        else:
           return lamVx,lamVy

    def lamVz(self,lam,V):
        """
        Return lambda * Vz.

        input
         -lam : T-grid
         -V : W grid

        output
         -lamVz : W grid
        """
        jpk=self.jpk
        #lamz=self.m_k(lam)
        lamz = self.gridT_2_gridW(lam)
        lamVz=N.zeros(V.shape)
        lamVz[...,0,:,:]=lam[...,0,:,:]*V[...,0,:,:]
        lamVz[...,1:jpk-1,:,:]=lamz[...,0:jpk-2,:,:]*V[...,1:jpk-1,:,:]
        lamVz[...,jpk-1,:,:]=lam[...,jpk-1,:,:]*V[...,jpk-1,:,:]
        return lamVz

    def lamVstag(self,lam,V):
        """
        Return lambda * V.

        input
         -lam : T-grid
         -V : vw,uw,f grid

        output
         -lamV :  vw,uw,f grid

        """
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
        #
        lamx=self.m_k(self.m_j(lam));
        lamx=self.setBC(self.setBC(lamx,'k',1),'j',-1)
        lamy=self.m_k(self.m_i(lam));
        lamy=self.setBC(self.setBC(lamy,'k',1),'i',-1)
        lamz=self.m_i(self.m_j(lam));
        lamz=self.setBC(self.setBC(lamz,'i',-1),'j',-1)
        #
        lamVx=lamx*V[0]
        #
        lamVy=lamy*V[1]
        #
        lamVz=lamz*V[2]
        #
        #mlamVx=self.set_mask(lamVx,self.vwmask)
        #mlamVy=self.set_mask(lamVy,self.uwmask)
        #mlamVz=self.set_mask(lamVz,self.fmask)
        #
        return lamVx,lamVy,lamVz

    def lamV(self,lam,V,stag_grd=False):
        """
        Wrapper function for lamV.
        """
        if stag_grd:
           return self.lamVstag(lam,V)
        else:
           return self.lamVnorm(lam,V)


    def dotC(self,a,b,stag_grd=False):
        """
        Return the dot product a.b.

        If stag_grd=False (default) :
        -----------------------------
        input :
           ax,bx : grid U
           ax,by : grid V
           az,bz : grid W (if present)

        output :
           p : grid T

        If stag_grd=True :
        ------------------
        input :
           ax,ay,az : grid vw,uw,f
           bx,by,bz : grid U,V,W

           example PV= dotC(q,grad sigma)

        output :
           p : grid fw
        """
        #
        if stag_grd==False:
            dim=len(a)
            a1=a[0]
            a2=a[1]
            b1=b[0]
            b2=b[1]
            p=self.setBC(self.m_i(a1)*self.m_i(b1),'i',1)
            p+=self.setBC(self.m_j(a2)*self.m_j(b2),'j',1)
            if dim>=3:
                a3=a[2]
                b3=b[2]
                p+=self.setBC(self.m_k(a3)*self.m_k(b3),'k',-1)
        #
        elif  stag_grd==True:
            a1=a[0]
            a2=a[1]
            a3=a[2]
            b1=b[0]
            b2=b[1]
            b3=b[2]
            #
            ma1=self.setBC(self.m_i(a1),'i',-1)
            ma2=self.setBC(self.m_j(a2),'j',-1)
            ma3=self.setBC(self.m_k(a3),'k',1)
            #
            mb1=self.setBC(self.m_j(self.setBC(self.m_k(b1),'k',1)),'j',-1)
            mb2=self.setBC(self.m_k(self.setBC(self.m_i(b2),'i',-1)),'k',1)
            mb3=self.setBC(self.m_j(self.setBC(self.m_i(b3),'i',-1)),'j',-1)
            #
            p=ma1*mb1+ma2*mb2+ma3*mb3
        #
        return p

    def crossC(self,a,b,Bmask=False):
        """
        Return the cross product a x b.
        
        input :
           ax,bx : grid U
           ax,by : grid V
           az,bz : grid W (if present)

        output :
           cx : grid vw
           cy : grid uw
           cz : grid f

        """
        #
        a1=a[0]
        a2=a[1]
        a3=a[2]
        b1=b[0]
        b2=b[1]
        b3=b[2]
        #
        px=self.setBC(self.m_k(a2),'k',1)*self.setBC(self.m_j(b3),'j',-1)
        px-=self.setBC(self.m_j(a3),'j',-1)*self.setBC(self.m_k(b2),'k',1)
        #
        py=self.setBC(self.m_i(a3),'i',-1)*self.setBC(self.m_k(b1),'k',1)
        py-=self.setBC(self.m_k(a1),'k',1)*self.setBC(self.m_i(b3),'i',-1)
        #
        pz=self.setBC(self.m_j(a1),'j',-1)*self.setBC(self.m_i(b2),'i',-1)
        pz-=self.setBC(self.m_i(a2),'i',-1)*self.setBC(self.m_j(b1),'j',-1)
        #
        if Bmask:
           px=self.set_mask(px,self.vwmask)
	   py=self.set_mask(py,self.uwmask)
	   pz=self.set_mask(pz,self.fmask)
        return px,py,pz



    def crossC2(self,a,b,Bmask=False):
        """
        Return the cross product a x b.

        input :
           ax : grid U
           ay : grid V
           az : grid W 

 	   bx : grid vw
           by : grid uw
           bz : grid f		
 

        output :
           cx : grid U
           cy : grid V
           cz : grid W

        """
        #
        a1=a[0]
        a2=a[1]
        a3=a[2]
        b1=b[0]
        b2=b[1]
        b3=b[2]
        #
	# to grid up right
	ma1_2=self.setBC(self.m_j(self.setBC(self.m_i(a1),'i',-1)),'j',-1)
	ma1_3=self.setBC(self.m_k(self.setBC(self.m_i(a1),'i',-1)),'k',1)
	ma2_1=self.setBC(self.m_i(self.setBC(self.m_j(a2),'j',-1)),'i',-1)
	ma2_3=self.setBC(self.m_k(self.setBC(self.m_j(a2),'j',-1)),'k',1)
	ma3_1=self.setBC(self.m_i(self.setBC(self.m_k(a3),'k',1)),'i',-1)
	ma3_2=self.setBC(self.m_j(self.setBC(self.m_k(a3),'k',1)),'j',-1)
	#
	mb1_2=self.setBC(self.m_k(b1),'k',1)
	mb1_3=self.setBC(self.m_j(b1),'j',-1)
	mb2_1=self.setBC(self.m_k(b2),'k',1)
	mb2_3=self.setBC(self.m_i(b2),'i',-1)
	mb3_1=self.setBC(self.m_j(b3),'j',-1)
	mb3_2=self.setBC(self.m_i(b3),'i',-1)
        #
        px=ma2_1*mb3_1
        px-=ma3_1*mb2_1
        #
        py=ma3_2*mb1_2
        py-=ma1_2*mb3_2
        #
        pz=ma1_3*mb2_3
        pz-=ma2_3*mb1_3
        #
        if Bmask:
           px=self.set_mask(px,self.umask)
           py=self.set_mask(py,self.vmask)
           pz=self.set_mask(pz,self.wmask)
        return px,py,pz

    
    #
    #   Differential operators (same as in OPA9)
    #
    
    def grad3D(self,q,Bmask=True):
        """
        Return the 3D gradient of a scalar field.

        input :  on T grid
        
        output : on U,V,W grid
        """
        #
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
        #
        gx=self.d_i(q)
        gx/=self.e1u[:,0:jpi-1]
        #
        gy=self.d_j(q)
        gy/=self.e2v[0:jpj-1,:]
        #
        gz=self.d_k(q)
        gz/=self.e3w_3D[1:jpk,...]
        #
        Bgx=self.setBC(gx,'i',-1)
        Bgy=self.setBC(gy,'j',-1)
        Bgz=self.setBC(gz,'k',1)
        #
	if Bmask:
	   Mgx=self.set_mask(Bgx,self.umask)
	   Mgy=self.set_mask(Bgy,self.vmask)
	   Mgz=self.set_mask(Bgz,self.wmask)
	else:
	   Mgx=Bgx
           Mgy=Bgy
           Mgz=Bgz
        #
        return Mgx,Mgy,Mgz

    def a_grad3D(self,vec):
	"""
	Return the adjoint  function grad3D at point vec.

	input :   on U,V,W grid
        output :  on T grid
	"""
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
	#
	a_Bgx=self.set_mask(vec[0],self.umask,0.)
        a_Bgy=self.set_mask(vec[1],self.vmask,0.)
        a_Bgz=self.set_mask(vec[2],self.wmask,0.)
	#
	a_gx=a_Bgx[:,:,0:jpi-1]
	a_gy=a_Bgy[:,0:jpj-1,:]
	a_gz=a_Bgz[1:jpk,:,:]
	#
	a_gx/=self.e1u[:,0:jpi-1]
	a_gy/=self.e2v[0:jpj-1,:]
	a_gz/=self.e3w_3D[1:jpk,...]
	#
	a_q=self.a_d_i(a_gx)+self.a_d_j(a_gy)+self.a_d_k(a_gz)
	#
	return a_q


    def dro_z(self,q,Bmask=True):
        """
        Return the vertical derivative of a scalar field.

        input :  on T grid

        output : on W grid
        """
        #
        jpk=self.jpk
        #
        gz=self.d_k(q)
        gz/=self.e3w_3D[1:jpk,...]
        #
        Bgz=self.setBC(gz,'k',1)
        #
        if Bmask:
           Mgz=self.set_mask(Bgz,self.wmask)
        else:
           Mgz=Bgz
        #
        return Mgz


    def curl3D(self,a):
        """
        Return the 3D curl of a vector field.

        input :  U,V,W grid

        output : vw,uw,f grid
        """
        #
        a1=a[0]
        a2=a[1]
        a3=a[2]
        #
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
        #
        cx=(self.d_j(self.e3w_3D*a3)[...,1:jpk,:,:] # not sure abour that
            -self.d_k(self.e2v*a2)[...,0:jpj-1,:])
        cx/=(self.e2v*self.e3w_3D)[...,1:jpk,0:jpj-1,:]
        #
        cy=(self.d_k(self.e1u*a1)[...,0:jpi-1]
            -self.d_i(self.e3w_3D*a3)[...,1:jpk,:,:]) # not sure abour that
        cy/=(self.e2u*self.e3w_3D)[...,1:jpk,:,0:jpi-1]
        #
        cz=(self.d_i(self.e2v*a2)[...,0:jpj-1,:]
            -self.d_j(self.e1u*a1)[...,:,0:jpi-1])
        cz/=(self.e1f*self.e2f)[...,0:jpj-1,0:jpi-1]
        #
        Bcx=self.setBC(self.setBC(cx,'j',-1),'k',1)
        Bcy=self.setBC(self.setBC(cy,'i',-1),'k',1)
        Bcz=self.setBC(self.setBC(cz,'i',-1),'j',-1)
        #
        Mcx=self.set_mask(Bcx,self.vwmask)
        Mcy=self.set_mask(Bcy,self.uwmask) 
        Mcz=self.set_mask(Bcz,self.fmask)
        #
        return Mcx,Mcy,Mcz

    def div3D(self,a):
        """
        Return the 3D divergence of a vector field.

        input :  grid U,V,W

        output : grid T
        """
        #
        a1=a[0]
        a2=a[1]
        a3=a[2]
        #
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
        #
        dz=N.zeros(a3.shape,dtype=self.dfloat)
        dz[...,0:jpk-1,0:jpj-1,0:jpi-1]=self.d_k(a3)[...,0:jpj-1,0:jpi-1]
        dz/=self.e3t_3D
        Bd=self.div2D((a1,a2))
        Bd+=dz
        #
        Md=self.set_mask(Bd,self.tmask)
        #
        return Md


    def grad2D(self,q):
        """
        Return the 2D gradient of a scalar field.

        input :  on T grid
        
        output : on U,V  grid
         
         """
        #
        jpi=self.jpi
        jpj=self.jpj
        #
        gx=self.d_i(q)
        gx/=self.e1u[:,0:jpi-1]
        #
        gy=self.d_j(q)
        gy/=self.e2v[0:jpj-1,:]
        #
        Bgx=self.setBC(gx,'i',-1)
        Bgy=self.setBC(gy,'j',-1)
        #
        Mgx=self.set_mask(Bgx,self.umask)
        Mgy=self.set_mask(Bgy,self.vmask)
        #
        return Mgx,Mgy

    def curl2D(self,a):
        """
        Return the vertical component of the curl of a vector field.
        
        """
        #
        a1=a[0]
        a2=a[1]
        #
        jpi=self.jpi
        jpj=self.jpj
        #
        cz=(self.d_i(self.e2v*a2)[...,0:jpj-1,:]-self.d_j(self.e1u*a1)[...,:,0:jpi-1])
        cz/=(self.e1f*self.e2f)[...,0:jpj-1,0:jpi-1]
        #
        Bcz=self.setBC(self.setBC(cz,'i',-1),'j',-1)
        #
        Mcz=self.set_mask(Bcz,self.fmask)
        #
        return Mcz

    def div2D(self,a):
	"""
        Return the 2D divergence of a vector field.

	method :assumes e3* are horizontally uniform.

        input :  grid U,V

        output : grid T
        """
	a1=a[0]
        a2=a[1]
        #
        jpi=self.jpi
        jpj=self.jpj
	#
        d=self.d_i(self.e2u*a1)[...,1:jpj,:]+self.d_j(self.e1v*a2)[...,:,1:jpi]
        d/=(self.e1t*self.e2t)[...,1:jpj,1:jpi]
        #
        Bd=self.setBC(self.setBC(d,'i',1),'j',1)
	#
	return Bd 

    #
    #   Integration  
    #

    # 3D z
    def m_integrate_dz(self,var_xyz,intgr_mask,grid='t'):
        """."""
        if grid=='t':
           dz = self.e3w_3D
        elif grid=='fw':
           dz = self.self.e3t_3D
        tab = var_xyz * dz * intgr_mask
        return N.sum(tab, axis=0)

    def integrate_dz(self,var_xyz,where=None,grid='t'):
        """Integrate along the vertical axis where where is True."""
        if grid=='t':
           mask0 =  dom.tmask
        elif grid=='fw':
           mask0 = dom.fwmask
        #
        if where is None:
           mask = N.array(mask0==1.,dtype=self.dfloat)
        else:
           mask = N.array(where*mask0==1.,dtype=self.dfloat)
        return self.m_integrate_dz(var_xyz,mask,grid)


    # 3D xy
    def m_integrate_dxdy(self,var_xyz,intgr_mask,grid='t'):
        """Integrate var_xyz horizontally where intgr_mask=1."""
        if grid=='t':
           dxdy = self.t_surf
        elif grid=='fw':
           dxdy = self.f_surf
        tab = var_xyz * dxdy * intgr_mask
        return N.sum(N.sum(tab,axis=1),axis=1)

    def integrate_dxdy(self,var_xyz,where=None,grid='t'):
        """
        Integrate var_xyz horizontally where where is True.
        input : where should be given on the same grid.
        """
        if grid=='t':
           mask0 =  self.tmask  
        elif grid=='fw':
           mask0 = self.fwmask
        #
        if where is None:
           mask = N.array(mask0==1.,dtype=self.dfloat)
        else:
           mask = N.array(where*mask0==1.,dtype=self.dfloat)
        #
        return self.m_integrate_dxdy(var_xyz,mask,grid)


    # 3D xyz
    def m_integrate_dxdydz(self,var_xyz,intgr_mask,grid='t'):
        """Integrate var_xyz where intgr_mask=1."""
        if grid=='t':
           dxdydz = self.t_vol
        elif grid=='fw':
           dxdydz = self.fw_vol
        tab = var_xyz * dxdydz * intgr_mask
        return N.sum(tab)

    def integrate_dxdydz(self,var_xyz,where=None,grid='t'):
        """
        Integrate var_xyz where where is True.
        input : where should be given on the same grid.
        """
        if grid=='t':
           mask0 =  self.tmask
        elif grid=='fw':
           mask0 = self.fwmask
        #
        if where is None:
           mask = N.array(mask0==1.,dtype=self.dfloat)
        else:
           mask = N.array(where*mask0==1.,dtype=self.dfloat)
        #
        return self.m_integrate_dxdydz(var_xyz,mask,grid)


    # 2D xy
    def m_integrate2D_dxdy(self,var_xy,intgr_mask,k=0,grid='t'):
        """Integrate var_xy horizontally where intgr_mask=1."""
        if grid=='t':
           dxdy = self.t_surf[k,...]
        elif grid=='fw':
           dxdy = self.f_surf[k,...]
        tab = var_xy * dxdy * intgr_mask
        return N.sum(tab)

    def integrate2D_dxdy(self,var_xy,where=None,k=0,grid='t'):
        """
        Integrate var_xy horizontally where where is True.
        input : where should be given on the same grid.
        """
        if grid=='t':
           mask0 =  self.tmask[k,...]
        elif grid=='fw':
           mask0 = self.fwmask[k,...]
        #
        if where is None:
           mask = N.array(mask0==1.,dtype=self.dfloat)
        else:
           mask = N.array(where*mask0==1.,dtype=self.dfloat)
        #
        return self.m_integrate2D_dxdy(var_xy,mask,k,grid)


# projection tools
#

def get_nvec(dom,vec): # should be included in the main class 
    """
    Return vec/norm(vec).
    """
    nnvec=dom.set_mask(N.sqrt(dom.normV(vec)),dom.tmask)
    nx,ny,nz=dom.lamV(1./nnvec,vec)
    nvec_x=dom.set_mask(nx,dom.umask,0)
    nvec_y=dom.set_mask(ny,dom.vmask,0)
    nvec_z=dom.set_mask(nz,dom.wmask,0)
    nvec_x[N.where(abs(nvec_x)>=1)]=0
    nvec_y[N.where(abs(nvec_y)>=1)]=0
    nvec_z[N.where(abs(nvec_z)>=1)]=0
    return nvec_x,nvec_y,nvec_z


def proj_n(dom,vec,nn): # should be included in the main class 
    """
    Return vec-(vec.nn) nn.

     input :  3U grid, nn should have a unit norm.
     output : 3U grid
    """
    projn=dom.set_mask(dom.dotC(vec,nn),dom.tmask,0.)
    compn=dom.lamV(projn,nn)
    nvec0=dom.set_mask(vec[0]-compn[0],dom.umask)
    nvec1=dom.set_mask(vec[1]-compn[1],dom.vmask)
    nvec2=dom.set_mask(vec[2]-compn[2],dom.wmask)
    nvec=(nvec0,nvec1,nvec2)
    return nvec


def comp_n(dom,vec,nn):# should be included in the main class 
    """
    Return (vec.nn) nn.

     input :  3U grid, nn should have a unit norm.
     output : 3U grid
    """
    projn=dom.set_mask(dom.dotC(vec,nn),dom.tmask,0.)
    compn=dom.lamV(projn,nn)
    nvec0=dom.set_mask(compn[0],dom.umask)
    nvec1=dom.set_mask(compn[1],dom.vmask)
    nvec2=dom.set_mask(compn[2],dom.wmask)
    nvec=(nvec0,nvec1,nvec2)
    return nvec

#  pressure (should be incuded in eos.py) 
#

def hydrostatic(dom,T,S,p0=1E5):
    """
    Return the hydrostatic pressure field (Pa).
    (1 dbar = 1e4 Pascal)

    according to \partial_z P = - \rho g

    """
    #
    jpk=dom.jpk
    #
    ph=N.zeros(T.shape)
    rho=eos.insitu(T,S,dom.depthT_3D)
    #
    ph[...,0,:,:]=0.5*grav*dom.e3w_3D[0,:,:]*rho[...,0,:,:]
    ph[...,1:jpk,:,:]=grav*dom.m_k(rho)*dom.e3w_3D[...,1:jpk,:,:]
    ph=ph.cumsum(axis=-3)
    ph+=p0
    ph=dom.set_mask(ph,dom.tmask)
    return ph

def surface(dom,ssh,rho0=1000):
    """
    Return the surface pressure associated with sea surface height.
    """
    ps=rho0*g*ssh
    ps=dom.set_mask(ps,dom.tmask[0,:])
    return ps

def pressure(dom,T,S,ssh=None):
    """
    Return the total pressure field
    """
    if ssh is None: 
       ssh=0.*T
    p=hydrostatic(dom,T,S)
    p+=surface(dom,ssh)
    p=dom.set_mask(p,dom.tmask)
    return p

# ===== end file =====
 
