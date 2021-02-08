#!/usr/bin/env python
#
"""
Sea-water equation of state and related routines.
"""

_version='1.0'
_author='J. Le Sommer, CNRS'



# import modules 
#################

import numpy as N
import math as m
#import Scientific.Functions.FirstDerivatives
import scipy

rau0     = 1020 # volumic mass of reference (kg/m3)
g        = 9.81

# core functions
###################"

def insitu(theta0,S,Z):
    """
    Return the in-situ density (kg/m**3) 
    """
    rho=rau0*insitu_anom(theta0,S,Z)+rau0
    #
    return rho

def alt_sigma_n(theta0,S,n):
    """
    Return sigma n (kg/m**3)
    """
    if n==0:
       return sig0(theta0,S)
    else:
       theta_n=theta0_2_theta_n(theta0,S,n)
       dep=N.zeros(theta0.shape)+n*1000
       sig_n=insitu(theta_n,S,dep)-1000
       #
       return sig_n


def sigma_n(theta0,S,n):
    """Return sigma n (kg/m**3), methode : cf A.-M. Treguier"""
    #
    dpr4=4.8314e-4
    dpd=-2.042967e-2 
    dprau0 = 1000.
    pref = n * 1000.
    dlref = pref
    #sigmai = 0.*theta0
    dlrs = N.sqrt(N.abs(S))
    dlt = theta0
    dls = S
    # Compute the volumic mass of pure water at atmospheric pressure.
    dlr1=((((6.536332e-9*dlt-1.120083e-6)\
                *dlt+1.001685e-4)\
               *dlt-9.095290e-3)\
              *dlt+6.793952e-2)\
             *dlt+999.842594e0
    # Compute the seawater volumic mass at atmospheric pressure.
    dlr2=(((5.3875e-9*dlt-8.2467e-7)\
               *dlt+7.6438e-5)\
              *dlt-4.0899e-3)\
             *dlt+0.824493e0

    dlr3=(-1.6546e-6*dlt+1.0227e-4)\
             *dlt-5.72466e-3
    # Compute the potential volumic mass (referenced to the surface).
    dlrhop=(dpr4*dls+dlr3*dlrs+dlr2)*dls+dlr1

    # Compute the compression terms.
    dle=(-3.508914e-8*dlt-1.248266e-8)\
            *dlt-2.595994e-6

    dlbw=(1.296821e-6*dlt-5.782165e-9)\
             *dlt+1.045941e-4

    dlb=dlbw+dle*dls

    dlc=(-7.267926e-5*dlt+2.598241e-3)\
            *dlt+0.1571896e0

    dlaw=((5.939910e-6*dlt+2.512549e-3)\
              *dlt-0.1028859e0)\
             *dlt-4.721788e0

    dla=(dpd*dlrs+dlc)*dls+dlaw

    dlb1=(-0.1909078e0*dlt+7.390729e0)\
             *dlt-55.87545e0

    dla1=((2.326469e-3*dlt+1.553190e0)\
              *dlt-65.00517e0)\
             *dlt+1044.077e0

    dlkw=(((-1.361629e-4*dlt-1.852732e-2)\
               *dlt-30.41638e0)\
              *dlt+2098.925e0)\
             *dlt+190925.6e0

    dlk0=(dlb1*dlrs+dla1)*dls+dlkw

    # Compute the potential density anomaly.
    sigmai=dlrhop/(1.0e0-dlref/(dlk0-dlref*(dla-dlref*dlb)))\
                       -dprau0
    return sigmai


def sig0(theta0,S):
    """
    Return the surface referenced potential density (kg/m**3)
    """
    dep=N.zeros(theta0.shape)
    sig=insitu(theta0,S,dep)-1000
    return sig


def insitu_anom(theta0,S,Z):
    """
      !!         We use  Jackett and McDougall (1995) equation of state.
      !!         the in situ density is computed directly as a function of
      !!         potential temperature relative to the surface (the opa t
      !!         variable), salt and pressure (assuming no pressure variation
      !!         along geopotential surfaces, i.e. the pressure p in decibars
      !!         is approximated by the depth in meters.
      !!              prd(t,s,p) = ( rho(t,s,p) - rau0 ) / rau0
      !!         with pressure                      p        decibars
      !!              potential temperature         t        deg celsius
      !!              salinity                      s        psu
      !!              reference volumic mass        rau0     kg/m**3
      !!              in situ volumic mass          rho      kg/m**3
      !!              in situ density anomalie      prd      no units
      !!         Check value: rho = 1060.93298 kg/m**3 for p=10000 dbar,
      !!          t = 40 deg celcius, s=40 psu
    """


    
    zsr=N.sqrt(N.abs(S))
    zt=theta0
    zs=S
    zh=Z
     
    # compute volumic mass pure water at atm pressure
    zr1= ( ( ( ( 6.536332e-9*zt-1.120083e-6 )*zt+1.001685e-4)*zt
             -9.095290e-3 )*zt+6.793952e-2 )*zt+999.842594
    # seawater volumic mass atm pressure
    zr2= ( ( ( 5.3875e-9*zt-8.2467e-7 ) *zt+7.6438e-5 ) *zt
           -4.0899e-3 ) *zt+0.824493
    zr3= ( -1.6546e-6*zt+1.0227e-4 ) *zt-5.72466e-3
    zr4= 4.8314e-4

    # potential volumic mass (reference to the surface)
    zrhop= ( zr4*zs + zr3*zsr + zr2 ) *zs + zr1

    # add the compression terms
    ze = ( -3.508914e-8*zt-1.248266e-8 ) *zt-2.595994e-6
    zbw= (  1.296821e-6*zt-5.782165e-9 ) *zt+1.045941e-4
    zb = zbw + ze * zs

    zd = -2.042967e-2
    zc =   (-7.267926e-5*zt+2.598241e-3 ) *zt+0.1571896
    zaw= ( ( 5.939910e-6*zt+2.512549e-3 ) *zt-0.1028859 ) *zt - 4.721788
    za = ( zd*zsr + zc ) *zs + zaw

    zb1=   (-0.1909078*zt+7.390729 ) *zt-55.87545
    za1= ( ( 2.326469e-3*zt+1.553190)*zt-65.00517 ) *zt+1044.077
    zkw= ( ( (-1.361629e-4*zt-1.852732e-2 ) *zt-30.41638 )
           *zt + 2098.925 ) *zt+190925.6
    zk0= ( zb1*zsr + za1 )*zs + zkw

    prd=(  zrhop / (  1.0 - zh / ( zk0 - zh * ( za - zh * zb ) )  )
           - rau0 ) / rau0

    return prd


def lapse_rate(s,t,p):
   """
   Compute adiabatic lapse rate (deg C/dBar) from salinity (psu), temperature (deg C) and pressure (dbar)

   method :	
   see http://fermi.jhuapl.edu/denscalc/spdcalc.html
   This calculator is based on an algorithm for the speed of sound published by Chen and Millero, 
   "Speed of sound in seawater at high pressures," J. Acoust. Soc. Am., Vol. 62, No. 5, 1129-1135, Nov 1977. 
   The underlying equations are valid for temperatures from -2 to 35 deg C, pressures from 0 to 10,000 dbar, 
   and practical salinity from 2 to 42.
   """ 
   #
   ds = s - 35.0
   atg = ((-2.1687e-16 * t + 1.8676e-14) * t - 4.6206e-13) * p * p
   atg+= (2.7759e-12 * t - 1.1351e-10 ) * ds * p
   atg+= (((-5.4481e-14 * t + 8.7330e-12) * t - 6.7795e-10) * t + 1.8741e-8) * p
   atg+= (-4.2393e-8 * t + 1.8932e-6 ) * ds
   atg+= ((6.6228e-10 * t - 6.8360e-8) * t + 8.5258e-6) * t + 3.5803e-5
   return atg


def theta_n(theta0,s,n):
   """
   Return potential temperature with reference pressure Pr=n*1000dBa
   """
   Pr=n*1000
   theta=theta0_2_theta(theta0,s,Pr)
   return theta

def theta0_2_theta_n(theta0,s,Pr):
   """
   Return potential temperature with reference pressure Pr.
   """
   P0=0
   dP=Pr-P0
   dT= dP*lapse_rate(s,theta0,(Pr+P0)/2.)
   theta_n=theta0+dT
   print '********************************************************************'
   print 'Caution : '
   print '---------'
   print 'A very rough estimate of potential temperature has been used !!!'
   print ' '
   print '********************************************************************'
   return theta_n


def beta(theta0,s,p):
    """
    Return the saline contraction coeeficient.

    input
       theta0 : deg
       s : psu
       p : db

    output 
       beta : (psu)^-1

    method 
    McDougall, Neutral surfaces - Journal of Physical Oceanography, vol.17,pp.1950-1964, 1987. 

    """ 
    th=theta0
    beta = 0.785567E-3 - 0.301985E-5*th
    beta+= 0.555579E-7*th**2 - 0.415613E-9*th**3
    beta+=(s-35.0)*(-0.356603E-6 + 0.788212E-8*th + 0.408195E-10*p - 0.602281E-15*p**2)
    beta+=(s-35.0)**2*0.515032E-8 + p*(-0.121555E-7 + 0.192867E-9*th - 0.213127E-11*th**2)
    beta+= p**2*(0.176621E-12 - 0.175379E-14*th) + p**3*(0.121551E-17)
    return beta


def alpha_over_beta(theta0,s,p):
    """
    Return the ratio of the thermal expansion coefficient to the saline contraction coeeficient.

    input
       theta0 : deg
       s : psu
       p : db

    output
      ab : psu (deg)^-1

    method
    McDougall, Neutral surfaces - Journal of Physical Oceanography, vol.17,pp.1950-1964, 1987.

    """
    th=theta0
    ab=  0.665157E-1 + 0.170907E-1*th
    ab+= -0.203814E-3*th**2 + 0.298357E-5*th**3 - 0.255019E-7*th**4
    ab+= (s-35.0)*(0.378110E-2 - 0.846960E-4*th - 0.164759E-6*p - 0.251520E-11*p**2) 
    ab+= (s-35.0)**2*(-0.678662E-5) + p*(0.380374E-4 - 0.933746E-6*th + 0.791325E-8*th**2)
    ab+= 0.512857E-12*p**2*th**2 - 0.302285E-13*p**3
    return ab


def alpha(theta0,s,p):
    """
    Return the thermal expansion coefficient.

    input
       theta0 : deg
       s : psu
       p : db

    output
      ab : (deg)^-1

    method
    McDougall, Neutral surfaces - Journal of Physical Oceanography, vol.17,pp.1950-1964, 1987.

    """
    alpha=beta(theta0,s,p)*alpha_over_beta(theta0,s,p)
    return alpha


# "not so core" functions
##########################
def rhoalpha(theta0,s,p):
    """
    Return rho*alpha.
    """
    zrho=   insitu(theta0,s,p)
    za=      alpha(theta0,s,p)
    return zrho*za

def rhobeta(theta0,s,p):
    """
    Return rho*beta.
    """
    zrho=   insitu(theta0,s,p)
    zb=       beta(theta0,s,p)
    return zrho*zb

def FLOAT_rhoalpha_p(theta0,s,p):
    """
    Return the derivative of rhoalpha with respect to pressure. 
    """
    def loc_rhoalpha(vp):
        return rhoalpha(theta0,s,vp)
    val=scipy.derivative(loc_rhoalpha,p,dx=0.1,order=3)
    return val


def FLOAT_rhobeta_p(theta0,s,p):
    """
    Return the derivative of rhobeta with respect to pressure.
    """
    def loc_rhobeta(vp):
        return rhobeta(theta0,s,vp)
    val=scipy.derivative(loc_rhobeta,p,dx=0.1,order=3)
    return val



def bn2(theta0,S,dom):
    """
    Return the stability frequency N2=g*(alpha d_z theta - beta d_z S).
    
    input : t grid
    output: w grid 
    """
    ralpha= alpha(theta0,S,dom.depthT_3D)
    rbeta=  beta(theta0,S,dom.depthT_3D)
    ra=dom.lamVz(ralpha,dom.dro_z(theta0))
    rb=dom.lamVz(rbeta,dom.dro_z(S))
    gz=g*(ra-rb)
    mgz=dom.set_mask(gz,dom.wmask)
    return mgz

def Gz(theta0,S,dom):
    """
    Return the vertical component of the neutral vector. 

    input : t grid
    output: w grid
    """
    ralpha= rhoalpha(theta0,S,dom.depthT_3D)
    rbeta=  rhobeta(theta0,S,dom.depthT_3D)
    ra=dom.lamVz(ralpha,dom.dro_z(theta0))
    rb=dom.lamVz(rbeta,dom.dro_z(S))
    gz=(ra-rb)
    mgz=dom.set_mask(gz,dom.wmask)
    return mgz


def beta_p(theta0,s,p):
    """
    Return the derivative of beta with respect to pressure.

    method : explicitely derive McDougall (1987)'s formula
    """
    th=theta0
    zbeta_p=(s-35.0)*( 0.408195E-10 - 0.602281E-15*p*2)
    zbeta_p+=+ (-0.121555E-7 + 0.192867E-9*th - 0.213127E-11*th**2)
    zbeta_p+= 2*p*(0.176621E-12 - 0.175379E-14*th) + 3*p**2*(0.121551E-17)
    return zbeta_p


def rho_p(theta0,s,p):
    """
    Return the derivative of in situ density with respect to pressure.

    method : explicitely deriving Jackett and McDougall (1995)'s formula
    """
    zsr=N.sqrt(N.abs(s))
    zt=theta0
    zs=s
    zh=p

    # compute volumic mass pure water at atm pressure
    zr1= ( ( ( ( 6.536332e-9*zt-1.120083e-6 )*zt+1.001685e-4)*zt
             -9.095290e-3 )*zt+6.793952e-2 )*zt+999.842594
    # seawater volumic mass atm pressure
    zr2= ( ( ( 5.3875e-9*zt-8.2467e-7 ) *zt+7.6438e-5 ) *zt
           -4.0899e-3 ) *zt+0.824493
    zr3= ( -1.6546e-6*zt+1.0227e-4 ) *zt-5.72466e-3
    zr4= 4.8314e-4

    # potential volumic mass (reference to the surface)
    zrhop= ( zr4*zs + zr3*zsr + zr2 ) *zs + zr1

    # add the compression terms
    ze = ( -3.508914e-8*zt-1.248266e-8 ) *zt-2.595994e-6
    zbw= (  1.296821e-6*zt-5.782165e-9 ) *zt+1.045941e-4
    zb = zbw + ze * zs

    zd = -2.042967e-2
    zc =   (-7.267926e-5*zt+2.598241e-3 ) *zt+0.1571896
    zaw= ( ( 5.939910e-6*zt+2.512549e-3 ) *zt-0.1028859 ) *zt - 4.721788
    za = ( zd*zsr + zc ) *zs + zaw

    zb1=   (-0.1909078*zt+7.390729 ) *zt-55.87545
    za1= ( ( 2.326469e-3*zt+1.553190)*zt-65.00517 ) *zt+1044.077
    zkw= ( ( (-1.361629e-4*zt-1.852732e-2 ) *zt-30.41638 )
           *zt + 2098.925 ) *zt+190925.6
    zk0= ( zb1*zsr + za1 )*zs + zkw

    #zrho=  zrhop / (  1.0 - zh / ( zk0 - zh * ( za - zh * zb ) )  )
    zk=  zk0 - zh * ( za - zh * zb )
    zu=zh/zk
    zk_p = -za + 2*zh * zb
    zu_p=( 1 - ( zh/zk ) * zk_p ) / zk
    zrho_p=(zrhop / ( 1.0 - zu  )**2 ) * zu_p
    return zrho_p


def Tb(theta0,s,p):
    """
    Return the thermobaric parameter Tb.
    Tb = beta*(alpha/beta)_p = alpha_p - (alpha/beta)*beta_p
    Tb ~ 2.7E-8 K-1.dbar-1 = 2.7E-12 K-1.Pa-1
    """
    print 'eos.Tb has not been checked yet...'
    return beta(theta0,s,p)*alpha_over_beta_p(theta0,s,p)
    #return alpha_p(theta0,s,p)-alpha_over_beta(theta0,s,p)*beta_p(theta0,s,p)

def alpha_over_beta_p(theta0,s,p):
    """
    Return the derivative of  alpha/beta with respect to pressure.

    method : explicitely deriving McDougall (1987)'s formula
    """
    th=theta0
    zab_p= (s-35.0)*( - 0.164759E-6 - 0.251520E-11*2*p)
    zab_p+= (0.380374E-4 - 0.933746E-6*th + 0.791325E-8*th**2)
    zab_p+= 0.512857E-12*2*p*th**2 - 0.302285E-13*3*p**2
    return zab_p	

def alpha_p(theta0,s,p):
    """
    Return the derivatives of alpha with respect to pressure.
    method : alpha_p = (alpha/beta)_p * beta + beta_p * (alpha/beta)
    """
    zb =     beta(theta0,s,p)
    zb_p =    beta_p(theta0,s,p)
    zab =       alpha_over_beta(theta0,s,p)
    zab_p =     alpha_over_beta_p(theta0,s,p) 
    return zab_p * zb + zab * zb_p 


def rhobeta_p(theta0,s,p):
    """
    Return the derivative of rho*beta with respect to pressure.
    """
    zrho=    insitu(theta0,s,p)
    zbeta=     beta(theta0,s,p)
    zbeta_p= beta_p(theta0,s,p)
    zrho_p=   rho_p(theta0,s,p)
    return zrho*zbeta_p+zbeta*zrho_p

def rhoalpha_p(theta0,s,p): 
    """
    Return the derivative of rho*alpha with respect to pressure.
    """
    zrhobeta=       rhobeta(theta0,s,p)
    zab=    alpha_over_beta(theta0,s,p)
    zrhobeta_p=   rhobeta_p(theta0,s,p)
    zab_p= alpha_over_beta_p(theta0,s,p)
    return zrhobeta*zab_p+zab*zrhobeta_p
