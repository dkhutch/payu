#!/usr/bin/env python
#
"""
Potential vorticity analysis tools.
"""


_version='1.0'
_author='J. Le Sommer, CNRS'
_dev="""
     - write individual callable class for each type of pv.
     """


import numpy as N
#import gridutils  
from PyDom import eos, miscutils


omega = 7.292115083046061e-5
deg2rad = N.pi/180
g = 9.81

# misc. utilitaries

def corio(dom,grid='t'):
    """Return Coriolis parameter."""
    if grid=='t':
       lat = dom.gphit
    elif grid=='f':
       lat = dom.gphif
    f = 2.*omega*N.sin(lat*deg2rad)
    return f

def fH(dom):
    """Return f/H."""
    if dom.config=='ORCA025':
       fH = corio(dom)/dom.hdepw
    else:
       print 'Depth not available for \
              configuration %s' % dom.config
    return fH


# core class

class pvtools:
    """
    Define the main class for PV analysis.
    """
    def __init__(self,dom,t,s,uvw=None):
        """
        input
         dom : a gridutils main class instance
         t,s : temperature and salinity on their grids
         uvw : (U,V,W) on their resp. grid 
        """
        #
        for att in dir(dom):
            exec('self.'+att+'=dom.'+att)
        self.temp = t
        self.sal = s
        #
        if not(uvw is None):
           self._add_uvw(uvw)
        #
        self._get_corio()

    def _get_corio(self):
        """Get the coriolis parameter arrays."""
        self.corio2D_t = corio(self,grid='t')
        self.corio3D_t = self.stretch(self.corio2D_t)
        self.corio2D_f = corio(self,grid='f')
        self.corio3D_f = self.stretch(self.corio2D_f)


    def _add_uvw(self,uvw):
        """Include the 3D-velocity field."""
        self.uvw = uvw
        self.u = self.uvw[0]
        self.v = self.uvw[1]
        self.w = self.uvw[2]

    def _get_insitu(self):
        """Get the insitu density."""
        if not(hasattr(self,'insitu')):
           self.insitu = eos.insitu(self.temp,self.sal,self.depthT_3D)

    def _get_bn2(self):
        """Get the Bruunt Vaissala frequency."""
        if not(hasattr(self,'bn2')):
           self.bn2 = eos.bn2(self.temp,self.sal,self)

    def _get_G(self):
        """
        Return G = rho * (beta * grad S - alpha * grad T)
        """
        if not(hasattr(self,'G')):
           rho=   eos.insitu(self.temp,self.sal,self.depthT_3D)
           alpha= eos.alpha(self.temp,self.sal,self.depthT_3D)
           beta=  eos.beta(self.temp,self.sal,self.depthT_3D)
           #
           ra=self.lamV(alpha,self.sgrad(self.temp)) #att
           rb=self.lamV(beta,self.sgrad(self.sal)) # att
           #
           self.G_over_rho=(rb[0]-ra[0],rb[1]-ra[1],rb[2]-ra[2])
           gx,gy,gz=self.lamV(rho,self.G_over_rho)
           #
           mgx=self.set_mask(gx,self.umask)
           mgy=self.set_mask(gy,self.vmask)
           mgz=self.set_mask(gz,self.wmask)
           #
           self.G =  mgx,mgy,mgz


    # Potential vorticity, vorticity, 
    #

    def lspv(self,grid='w'):
        """
        Return the large scale potential vorticity  f*N2/g.
        """
        self._get_bn2()
        if grid=='t':
           N2 = self.gridW_2_gridT(self.bn2)
           mask = self.tmask
        elif grid=='w':
           N2 = self.bn2 
           mask = self.wmask
        #   
        Q = self.corio3D_t * N2 / g
        mQ = self.set_mask(Q,mask)
        #
        return mQ


    def lsnpv(self,b):
        """
        Return the large scale neutral potential vorticity b*f*N2/g.
        """
        #
        Q = b * self.lspv(grid='t')
        mQ = self.set_mask(Q,self.tmask)
        #
        return mQ


    def ls_ertel(self,lam):
        """
        Return the large scale potential vorticity associated with 
        scalar field lam.
        """
        nul=N.zeros(self.temp.shape,dtype=N.float64)
        #
        self._get_insitu()
        dlamdz = self.dro_z(lam)
        #
        Q=self.dotC((nul,nul,self.corio3D_f),(nul,nul,dlamdz),stag_grd=True)
        Q/=self.gridT_2_gridfw(self.insitu)
        #
        mQ=self.set_mask(Q,self.fwmask)
        return  mQ

    
    def ls_pv_sn(self,n=0):
        """
        Return the large-scale Ertel PV associated with sigma n.
        """
        Q=self.ls_ertel(-eos.sigma_n(self.temp,self.sal,n))
        return Q


    def ls_pv_s0(self):
        """
        Return the large-scale PV associated with sigma 0.
        """
        return self.ls_pv_sn(n=0)


    def ertel(self,lam):
        """
        Return Ertel's potential vorticity associated with scalar lambda.
        
         input
           lam: grid T
           
         output
           Q : grid fw
           
        """
        self._get_insitu()
        #
        qa = self.absolute_vort()
        glam = self.grad3D(lam)
        #
        Q = self.dotC(qa,glam,stag_grd=True)
        Q/= self.gridT_2_gridfw(self.insitu)
        #
        mQ=self.set_mask(Q,self.fwmask)
        return  mQ

    def pseudo_ertel(self):
        """Return neutral ertel PV / b, grid fw"""
        #
        if not(hasattr(self,'G')): 
           self._get_G
        qa = self.absolute_vort()
        glam_ov_rho = -self.G_over_rho
        Q = self.dotC(qa,glam_ov_rho,stag_grd=True)
        #
        mQ=self.set_mask(Q,self.fwmask)
        return  mQ

    def pv_s0(self):
	return self.pv_sn(n=0)

    def pv_sn(self,n=0):
        """
        Return Ertel's PV associated with sigma n (grid fw).
        """
        #
        Q=self.ertel(-eos.sigma_n(self.temp,self.sal,n))
        return Q
        
    def absolute_vort(self):
        """
        Return the absolute vorticity vector
        (grid vw, grid uw, grid f).
        """
        #
        qax,qay,qaz=self.curl3D(self.uvw)
        qaz+= self.corio2D_f
        #
        mqax = self.set_mask(qax,self.vwmask)
        mqay = self.set_mask(qay,self.uwmask)
        mqaz = self.set_mask(qaz,self.fmask) 
        #
        return mqax,mqay,mqaz
        
    def absolute_vort_z(self):
        """
        Return the vertical component of the absolute 
        vorticity vector (f-grid).
        """
        #
        qaz=self.curl2D((self.u,self.v))
        qaz+= self.corio2D_f
        # 
        mqaz = self.set_mask(qaz,self.fmask)
        #
        return mqaz


# Potential vorticity fluxes
#


def F_adv(dom,U,q):
    """
    Return the advective flux of scalar quantity q.
    input
      U=(u,v,w)
      u : grid U
      v : grid V
      w : grid W 
      Q : grid fw
      
    output
      Jax : grid u 
      Jay : grid v 
      Jaz : grid w 
    """
    eq = extend_q(dom,q) # not optimal...
    u = U[0]
    v = U[1]
    w = U[2]
    # fw -> u
    qu = dom.setBC(dom.m_k(dom.setBC(dom.m_j(eq),'j',1)),'k',-1) 
    # fw -> v
    qv = dom.setBC(dom.m_k(dom.setBC(dom.m_i(eq),'i',1)),'k',-1)
    # fw -> w
    qw = dom.setBC(dom.m_i(dom.setBC(dom.m_j(eq),'j',1)),'i',1) 
    # combine
    qu*= u
    qv*= v
    qw*= w   
    # mask
    mqu = dom.set_mask(qu,dom.umask)
    mqv = dom.set_mask(qv,dom.vmask)
    mqw = dom.set_mask(qw,dom.wmask)
    #
    return mqu,mqv,mqw

def hadvQ(dom,U,q,grid='fw'):
    """
    Return the horizontal advection Uh . gradh Q  of scalar quantity q.
    input
      U=(u,v,w)
      u : grid U
      v : grid V
      w : grid W
      Q : grid fw

    output
      adv : grid T
    """
    if grid=='fw':
       qt = dom.gridfw_2_gridT(q)
       qt[0,...] = qt[1,...]
    elif grid=='t':
       qt = q
    Uh = (U[0],U[1])
    gradhq = dom.grad2D(qt)
    adv = dom.dotC(Uh,gradhq)
    madv = dom.set_mask(adv,dom.tmask)
    return madv    

class grad_lam_times:
    def __init__(self,dom,lam):
        """
        Define a callable class to compute \nabla lambda \times * 
        input
          lambda : grid T
        """
        self.glam = self.grad3D(lam)

    def __call__(self,F):
        """
        Return \nabla lambda \times (F).
        input
          F=(Fu,Fv,Fw)
          Fu : grid U
          Fv : grid V
          Fw : grid W

        output
          J=(Jx,Jy,Jz)
          Jx : grid vw
          Jy : grid uw
          Jz : grid f
        """
        return dom.crossC(glam,F,Bmask=True)  


#    def dlam_qabs(self,dlam,qabs,Bmask=False):
#        """
#        Return the vortical flux of scalar dlam.
#
#        Bon ok cette function est inutile...
#        
#        input
#           qabs=(qax,qay,qaz)
#           qax : grid vw
#           qay : grid uw
#           qaz : grid f
#           dlam : grid T
#
#        output
#           Fx : grid vw
#           Fy : grid uw
#           Fz : grid f
#
#        """
#        Fx=dlam*qabs[0]
#        Fy=dlam*qabs[1]
#        Fz=dlam*qabs[2]
#        #
#        return Fx,Fy,Fz
#
#
#    def Jtherm(self,T,S,ssh,lam):
#        """
#        Return the thermobaric PV flux (cf Marshall).
#        
#        """


# miscellaneous       
#
def extend_q(dom,q,msk_value=1.E20):
    """Extend b obtained with method GxV to suit get_gamma."""
    bb = dom.set_mask(q,dom.fwmask,msk_value=msk_value)
    bb = extend_var(dom,bb,shift=-1,axis=0,msk_value=msk_value)
    bb = extend_var(dom,bb,shift=1,axis=0,msk_value=msk_value)
    bb = extend_var(dom,bb,shift=-1,axis=1,msk_value=msk_value)
    bb = extend_var(dom,bb,shift=1,axis=1,msk_value=msk_value)
    bb = extend_var(dom,bb,shift=-1,axis=2,msk_value=msk_value)
    bb = extend_var(dom,bb,shift=1,axis=2,msk_value=msk_value)
    return bb

def extend_var(dom,var,shift=-1,axis=0,msk_value=1E20):
    # should be included in gridutils.py
    """Extend a numpy array along a given axis."""
    #
    # get the initial mask
    if msk_value==1.E20:
       mask = -N.greater_equal(var,1.E20)
    else:
       mask =   N.not_equal(var,msk_value)
    # shift mask
    smask = miscutils.roll(mask,shift,axis)
    svar = miscutils.roll(var,shift,axis)
    # new value
    umask = mask + smask
    bmask =  umask *( -mask )
    bvar = bmask * svar
    # add
    sum = (var*mask + bvar)
    msum = dom.set_mask(sum,N.floor(umask),msk_value=msk_value)
    return msum
 
