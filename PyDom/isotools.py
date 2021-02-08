#!/usr/bin/env python
#
"""
Tools to perform  projection on isosurfaces.
"""

_version='1.0'
_author='J. Le Sommer, CNRS'
_dev="""
     - isosurf to generalize isoline in 3D. 
     """


import numpy as N
import numpy.core.ma as ma
from PyDom import miscutils
from PyDom import plotutils
import numarray

aconv = numarray.array

hgrids={'T':'T','f':'f','U':'U','V':'V','W':'f','vw':'V','uw':'U','fw':'f'}
vgrids={'T':'T','f':'T','U':'T','V':'T','W':'W','vw':'W','uw':'W','fw':'W'}
         
class isoline:
    """
    Define tools to performs computation on isolines.

    attributes : 
     verts : ordered list of (j,i); used to build masks
     maskf : locus of f-point along the line 
     masku,maskv : locus and orientation of the cross fluxes 

    functions : 

    """
    def __init__(self,dom,**kwargs):
       """
       input
           dom : an instance of the gridutils.domain class
       """
       for att in dir(dom):
           exec('self.'+att+'=dom.'+att)
       for key in kwargs:
           exec('self.'+key+'=kwargs[key]')
       if hasattr(self,'verts'):
          self._setup_from_verts()
       if hasattr(self,'latlon1') and hasattr(self,'latlon2'):
          self._setup_from_ends()
       if hasattr(self,'condT'): 
          self._get_verts=False
          self._setup_from_condT()
       if hasattr(self,'maskU') and hasattr(self,'maskV'):
          self._setup_from_uvmasks()
       #self._get_s_coord()
       self._get_length()
       print 'beta version. be cautious with circumpolar contours...'
         
    def _setup_from_verts(self):
        """
        Set the masks from verts.
        fluxes ar chosen to be +ve from left to right.
        """
        self.len = self.verts.__len__()# length  
        # mask f
        self.maskf = N.zeros(self.fmask[0,...].shape)
        Nverts = N.array(self.verts)
        tabjis = (Nverts[:,0],Nverts[:,1])
        self.maskf[tabjis]=1.
        # mask u,v
        self.masku = N.zeros(self.umask[0,...].shape)
        self.maskv = N.zeros(self.vmask[0,...].shape)
        pair_list=[] # work on pairs to set the orientation of fluxes
        for ji in xrange(self.len-1):
             pair_list.append((self.verts[ji],self.verts[ji+1]))
        if self._is_closed:
             pair_list.append((self.verts[1],self.verts[-1]))
        for pair in pair_list:
            j = pair[0][0]
            i = pair[0][1]
            nj = pair[1][0]
            ni = pair[1][1]  
            dj = nj - j
            di = ni - i 
            if dj == 1: 
               self.masku[nj,ni]+=dj            
            elif dj == -1:
               self.masku[j,i]+=dj
            elif di == 1: 
               self.maskv[nj,ni]+=-di
            elif di == -1:
               self.maskv[j,i]+=-di
 
    def _setup_from_ends(self):
        """Set up verts from latlon1 and latlon2."""
        # verts 
        self.verts=[]  
        ll1 = self.latlon1
        ll2 = self.latlon2
        jlat1, ilon1 = self.find_point(lat0=ll1[0],lon0=ll1[1],grid='f')
        jlat2, ilon2 = self.find_point(lat0=ll2[0],lon0=ll2[1],grid='f')
        self.verts.append((jlat1, ilon1))
        dji = lambda j,i:self.dist_points(j,i,jlat2,ilon2,grid='f')  
        j = jlat1; i = ilon1
        d = dji(jlat1,ilon1) 
        while d > 0.:
           djp1i = dji(j+1,i)
           djm1i = dji(j-1,i)
           djip1 = dji(j,i+1)
           djim1 = dji(j,i-1)
           dlist = [djp1i,djm1i,djip1,djim1]
           d = min(dlist)
           if d == djp1i:
              self.verts.append((j+1,i))
              j+=1
           if d == djm1i:
              self.verts.append((j-1,i))
              j-=1
           if d == djip1:
              self.verts.append((j,i+1))
              i+=1
           if d == djim1:
              self.verts.append((j,i-1))
              i-=1
        # mask f,u,v
        self._setup_from_verts()

    def _setup_from_condT(self):
        """Set up verts from condT."""
        # f mask 
        jpi=self.jpi
        jpj=self.jpj
        self.maskf = 0*self.condT
        bcondT = N.zeros((jpj+1,jpi+1),dtype=N.bool)
        bcondT[0:jpj,0:jpi]=self.condT[:]
        bcondT[jpj,1:jpi]=self.condT[jpj-1,1:jpi]
        bcondT[1:jpj,jpi]=self.condT[1:jpj,jpi-1]
        self.maskf[:]= (bcondT[0:jpj,0:jpi] + bcondT[0:jpj,1:jpi+1]\
                 + bcondT[1:jpj+1,0:jpi] + bcondT[1:jpj+1,1:jpi+1])\
                 * (1 - bcondT[0:jpj,0:jpi] * bcondT[0:jpj,1:jpi+1]\
                 * bcondT[1:jpj+1,0:jpi]*bcondT[1:jpj+1,1:jpi+1])
        
        # verts # only used for comparisons between verts
        if self._get_verts:
           self._get_verts_from_maskf()
 
        # u,v masks
        mT = N.array(self.condT,dtype=N.bool)
        mTvp1 = miscutils.roll(mT,1,-2)
        mTup1 = miscutils.roll(mT,1,-1)
        mu_in = (1-mT)*mTup1  # True where u-flux is directed inside 
        mu_out = mT*(1-mTup1) # True where u-flux is directed outside
        mv_in = (1-mT)*mTvp1  # True where v-flux is directed inside
        mv_out = mT*(1-mTvp1) # True where v-flux is directed outside
        self.masku = N.array(mu_in,dtype=N.float64)-N.array(mu_out,dtype=N.float64)
        self.maskv = N.array(mv_in,dtype=N.float64)-N.array(mv_out,dtype=N.float64)
           

    def _get_verts_from_maskf(self,i0=-1):
        s= N.array(N.where(self.maskf==1))
        vert_list=[]
        for ji in xrange(s.shape[1]):
            vert_list.append(s[:,ji])
        tablist = list_2_array(vert_list)
        gv0 = N.array(vert_list[i0]) # choose a first
        print 'Try with first vertex at ',gv0
        gv1 = N.array(list_next(tablist,gv0)[0]) # get a neighbour
        if (gv0<=gv1).all(): # reorder
            v0 = gv0
            v1 = gv1
        else:
            v0 = gv1
            v1 = gv0
        if v0[0]==v1[0]: # east/west
           if self.condT[v1[0],v1[1]]==1: # if south is inside
              vfirst = v0
              vnext = v1
           else:
              vfirst = v1
              vnext = v0
        elif v0[1]==v1[1]: # north/south
           if self.condT[v1[0],v1[1]]==1: # if west is inside
              vfirst = v1
              vnext = v0
           else:
              vfirst = v0
              vnext = v1
        self.verts,flag=sort_vertlist(vert_list,vfirst,vnext)
        if not(flag):
           print 'Problem within isotools.sort_vertlist()'
           #print 'Get masks from self.verts'
           #self._setup_from_verts()
        if is_next(self.verts[0],self.verts[-1]):
           self.verts.append(self.verts[0])


    def _setup_from_uvmasks(self):
        """May be one day..."""
        print '_setup_from_uvmasks() not implemented yet.'
 
    def _is_closed(self):    
        """Test whether self  is closed or not."""
        return self.verts[0]==self.verts[-1]
    
    def _get_length(self):
        """Get the lenght of the line."""  
        varT_u = N.abs(self.masku) * self.e2u 
        varT_v = N.abs(self.maskv) * self.e1v
        l = varT_u.sum(axis=-1).sum(axis=-1)+varT_v.sum(axis=-1).sum(axis=-1)
        self.length = l    
 
    def plot(self):
        """Various plots for testing purposes."""
        mu = N.ones(self.umask.shape) * self.masku
        mv = N.ones(self.vmask.shape) * self.maskv
        plotutils.plot2D(self,self.maskf,0,1,grid='f',show=False)
        plotutils.quiver2D(self,mu,mv,0)        
 
    def flux_accros(self,varU,varV,varT=None):
        """Return the flux varT*(varU,varV) across the line."""
        if varT is None: 
           varT = N.ones(self.tmask.shape,dtype=N.float64)
        varT_u = self.set_mask(self.gridT_2_gridU(varT),self.umask,0.) \
               * self.masku * self.e2u * varU
        varT_v = self.set_mask(self.gridT_2_gridV(varT),self.vmask,0.) \
              *  self.maskv * self.e1v * varV
        m = varT_u.sum(axis=-1).sum(axis=-1)+varT_v.sum(axis=-1).sum(axis=-1)
        return m

    def mean_along(self,varT):
        """Return the mean of varT along self."""
        varT_u = self.set_mask(self.gridT_2_gridU(varT),self.umask,0.) \
               * N.abs(self.masku) * self.e2u  
        varT_v = self.set_mask(self.gridT_2_gridV(varT),self.vmask,0.) \
               * N.abs(self.maskv) * self.e1v
        lenT_u = self.set_mask(self.tmask,self.tmask,0.) \
               * N.abs(self.masku) * self.e2u
        lenT_v = self.set_mask(self.tmask,self.tmask,0.) \
              * N.abs(self.maskv) * self.e1v
        m = varT_u.sum(axis=-1).sum(axis=-1)+varT_v.sum(axis=-1).sum(axis=-1)
        l = lenT_u.sum(axis=-1).sum(axis=-1)+lenT_v.sum(axis=-1).sum(axis=-1) 
        return N.nan_to_num(m/l)

    def value_along(self,varT):
        """.""" 

def sort_vertlist(vert_list,vert1,vert2):
    """Sort a list of vertices."""
    flag = True
    len = vert_list.__len__()
    tablist = list_2_array(vert_list)
    clist = array_2_list(tablist) # local copy
    sorted_list=[]
    sorted_list.append(N.array(vert1))
    clist=rm_equal(clist,vert1) 
    sorted_list.append(N.array(vert2))
    clist=rm_equal(clist,vert2)
    for ji in xrange(len-2):
        vp = sorted_list[-2]
        vji = sorted_list[-1]
        tablist= list_2_array(clist)
        lnext=list_next(tablist,vji)# actually only one item (cf rm_equal)
        tabnext= list_2_array(lnext) 
        if lnext.__len__()>2: 
           print 'Error in sort_vertlist().'
           print 'cannot find the next item.' 
        litem=find_not_equal(tabnext,vp)
        if litem==[]:
           print 'error in sort_vertlist' 
           print 'vertlist is probably not connex...'
           flag = False
           break 
        vn = tabnext[litem[0]]
        sorted_list.append(vn)
        clist=rm_equal(clist,vn)    
    return sorted_list,flag
    
def find_next(tabverts,vert0):# should be vectorized 
    """Return indices where is_next(tabverts[ji,:],vert0)."""
    lji = []
    for ji in xrange(tabverts.shape[0]):
        if is_next(tabverts[ji],vert0):
           lji.append(ji)
    return lji    

def list_next(tabverts,vert0):
    """Return a list of element found in tabverts next to vert0."""
    indices = find_next(tabverts,vert0)
    list =[]
    for index in indices:
        list.append(tabverts[index])
    return list

def find_equal(tabverts,vert0):# should be vectorized
   """Return indices where tabverts[ji,:]=vert0."""
   lji = []
   for ji in xrange(tabverts.shape[0]):
        if (N.array(tabverts[ji])==N.array(vert0)).all():
           lji.append(ji)
   return lji

def find_not_equal(tabverts,vert0):# should be vectorized
   """Return indices where tabverts[ji,:]/=vert0."""
   lji = []
   for ji in xrange(tabverts.shape[0]):
        if not((N.array(tabverts[ji])==N.array(vert0)).all()):
           lji.append(ji)
   return lji


def rm_equal(vert_list,vert):
    """Return list without item vert."""
    tabverts = list_2_array(vert_list)
    lji = find_equal(tabverts,vert) 
    for ji in lji:     
        vert_list.__delitem__(ji)
    return vert_list

def is_next(vert1,vert2):
    """Return True if (di=0 and dj=1) or (di=1 and dj =0)."""
    dj = N.abs(vert1[0]-vert2[0])
    di = N.abs(vert1[1]-vert2[1])
    if (di==0 and dj==1) or (di==1 and dj==0):
       return True
    else: 
       return False

def list_2_array(vertlist):
    return N.array(vertlist,dtype=N.int)

def array_2_list(avert):
    vert_list=[]
    for ji in xrange(avert.shape[0]):
        vert_list.append(avert[ji,:])
    return vert_list 

class isoproj:
    """
    Define a function which performs projections on an isosurface.
    
    """

    def __init__(self,dom,vref,val):
        """
        input 
           dom : an instance of the gridutils.domain class
           vref : a T-grid variables (monotonicity is required)
           val : scalar value
        """
        #
        # inherites some attributes
        self.val=val
        for att in dir(dom):
            exec('self.'+att+'=dom.'+att)
        self._setup(vref)


    def _setup(self,vref):
        """
        Set the depth Z of the isosurface vref=val.
        """
        self.depth_iso=self.get_depth_iso(vref,self.val)
         

    def __call__(self,var,grid='T'):
        """
        Return var projected on the predefined isosurface.

        input
           var : 3D array
           hgrid : horizontal grid of variable var 

        output
           vout : 2D array of variable var (same hgrid)
                   (masked array)
            
        """
        #
        Z=self.set_gridH(self.depth_iso,grid)
        vout=self.get_val_iso(var,Z,grid)
        #
        return vout
         
    #  core functions...
    #

    def set_gridH(self,q,grid='T'):
        """
        Return var (T grid) interpolated on hgrid

        input
           var : T-grid array
           hgrid : string indicating the grid T

        """
        #
        hgrid=hgrids[grid]
        #
        if hgrid=='T':
            new_q=q
             
        elif hgrid=='U':
            new_q=self.setBC(self.m_i(q),'i',-1)
            new_q[...,-1]=q[...,-1]
             
        elif hgrid=='V':
            new_q=self.setBC(self.m_j(q),'j',-1)
            new_q[...,-1,:]=q[...,-1,:]
             
        elif hgrid=='f':
            new_q=self.setBC(self.m_j(self.setBC(self.m_i(q),'i',-1)),'j',-1)
            new_q[...,-1]=q[...,-1]
            new_q[...,-1,:]=q[...,-1,:]
        #
        return new_q


    def get_depth_iso(self,vref,val,mask_value=1E20):
        """
        Return the depth Z (masked array) where vref=var.

        input
           vref : T-grid variable
           val : scalar 

        ouput
           Z : 2D array, Tgrid
        """
        #
        depth=self.depthT_3D
        #
        vm,vp,dm,dp=self.slice_around_val(vref,val,depth)
       
        Z=self.lin_interp(val,vm,vp,dm,dp)
        return Z


    def get_val_iso(self,var,Z,grid='T',mask_value=1E20):
        """
        Return an 2D array of var at depth Z.

        input
           var : 3D array
           Z : 2D array of depth
           grid : string indicating the grid type for var

        output
           vout 2D array of var interpolated at depth Z
        """
        #
        vgrid=vgrids[grid]
        if vgrid=='T':
            depth=self.depthT_3D
        elif vgrid=='W':
            depth=self.depthW_3D

        dm,dp,vm,vp=self.slice_around_val(depth,Z,var)
        val_iso=self.lin_interp(Z,dm,dp,vm,vp)
        return val_iso
         

    #  some other functions ...
    #

    def slice_around_val(self,a,val_a,b,mask_value=1E20):
        """
        Return xy-hyperslices of a and b
        before and after a=zero, else masked. 

        output
           a_m,a_p : masked array
           b_m,b_p
        """
        #
        jpi=self.jpi
        jpj=self.jpj
        jpk=self.jpk
        #
        test=a-val_a
        #test=ma.masked_array(test)
        test=ma.masked_greater_equal(test,mask_value)
        
        indices=N.where((test[...,0:jpk-1,:,:]*test[...,1:jpk,:,:])<0)
        #
        shape=(jpj,jpi)
        ashape=(jpk,jpj,jpi)
        a_m=N.ones(shape,dtype=N.float64)*mask_value
        a_p=N.ones(shape,dtype=N.float64)*mask_value
        b_m=N.ones(shape,dtype=N.float64)*mask_value
        b_p=N.ones(shape,dtype=N.float64)*mask_value

         
        #what follows should be ported to Fortran

        mask=N.ones(shape,dtype=bool)
     
        for npt in xrange(len(indices[-3])):
            jk=indices[-3][npt]
            jj=indices[-2][npt]
            ji=indices[-1][npt]
            a_m[...,jj,ji]=a[...,jk  ,jj,ji]
            a_p[...,jj,ji]=a[...,jk+1,jj,ji]
            b_m[...,jj,ji]=b[...,jk  ,jj,ji]
            b_p[...,jj,ji]=b[...,jk+1,jj,ji]
            
            mask[jj,ji]=False
        

        a1=ma.masked_array(a_m,mask)
        a2=ma.masked_array(a_p,mask)
        b1=ma.masked_array(b_m,mask)
        b2=ma.masked_array(b_p,mask)



        return a1,a2,b1,b2

     
    def lin_interp(self,a,a1,a2,b1,b2):
        """
        Return b
        """
        #
        r = (a - a1) / (a2 - a1)
        b = b1 + r * (b2 - b1)
        return b







# old unused material : 
        #self.cmask=N.zeros(self.tmask[0,...].shape)
        #self.condf = condT_2_condf(self,self.condT)
        #subspace = N.where(self.condf*self.fmask[0,...]==1.)
        #self.cmask[subspace]=1
        #c=pylab.contour(aconv(self.cmask),[0.999])
        #self._cverts=c.collections[0].get_verts()
#
#def condT_2_condf(dom,condT):
#    jpi=dom.jpi
#    jpj=dom.jpj
#    condf = 0*condT
#    bcondT = N.zeros((jpj+1,jpi+1),dtype=N.bool)
#    bcondT[0:jpj,0:jpi]=condT[:]
#    condf[:]= bcondT[0:jpj,0:jpi] + bcondT[0:jpj,1:jpi+1]\
#            + bcondT[1:jpj+1,0:jpi] + bcondT[1:jpj+1,1:jpi+1]
#    return condf
#
#def condT_2_maskf(dom,condT):
#    jpi=dom.jpi
#    jpj=dom.jpj
#    maskf = 0*condT
#    bcondT = N.zeros((jpj+1,jpi+1),dtype=N.bool)
#    bcondT[0:jpj,0:jpi]=condT[:]
#    maskf[:]= (bcondT[0:jpj,0:jpi] + bcondT[0:jpj,1:jpi+1]\
#            + bcondT[1:jpj+1,0:jpi] + bcondT[1:jpj+1,1:jpi+1])\
#            * (1 - bcondT[0:jpj,0:jpi] * bcondT[0:jpj,1:jpi+1]\
#            *   bcondT[1:jpj+1,0:jpi]*bcondT[1:jpj+1,1:jpi+1])
#    return maskf
#
