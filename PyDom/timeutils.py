#!/usr/bin/env python
#
"""
Defines tools to handle nD+time arrays.  

This module provides :
 - a time dependent array format  
 - various time filters

"""


_version='1.0'
_author='J. Le Sommer, CNRS'
_dev="""
     - a converter to adapt any fonction for dom arrays
       to work with time-arrays.
     """


import math
import numpy as N
import numpy.core.ma as M
import pyclimate.LanczosFilter as LCZ
import scipy as S
import scipy.ndimage as ND
import scipy.stats   as STS

n_per_yr={'yr':1,'3m':4,'mthly':12,'7d':52,'5d':73}
d_per_t={'yr':365,'3m':120,'mthly':30,'7d':7,'5d':5}

mval=-1#1E20

#
# main class
#

class timearray:
    """
    Define a format for time dependent arrays.

    method : associate a time_axes to the array
    remark : so far, the only time unit is 'day'
    """
    def __init__(self,array,add_dim=False,freq='5d',t0=0,copy=False):
        """
        array can be : 
         - a numpy array 
         - a masked array
         - a numarray array
         - a frying pan (not tested)
        """
        if add_dim:
           nshape = [int(i) for i in array.shape]
           nshape.insert(0,1)
           marray=N.reshape(array,nshape)
        else: 
           marray = array
        #
        self.freq=freq
        self.len=marray.shape[0]
        self._npy=n_per_yr[freq]
        self._dps=d_per_t[freq]
        self._t0=t0
        self._tend=t0+(self.len-1)*self._dps
        self.time_axis=S.linspace(self._t0,self._tend,self.len)
        self.time_unit='days'
        if copy: 
           self.__array__=marray.copy()
        else: 
           self.__array__=marray

    def __call__(self,it=None):
        """ 
        Return array[it,...]. 
        """ 
        if it is None:
           return self.__array__
        else:
           return self.__array__[it,...]

    def add(self, array2,add_dim=False):
        """
        Grow timearray with array2.
        """ 
        if add_dim:
           nshape = [int(i) for i in array2.shape]
           nshape.insert(0,1)
           marray2=N.array(N.reshape(array2,nshape))
        else:
           marray2 = array2

        tuple=(self.__array__,marray2)
        try:
           self.__array__=N.core.ma.concatenate(tuple)
        except:
           print "These arrays don't have the same shape."
           return
        self.len+=1
        self._tend+=self._dps
        self.time_axis=S.linspace(self._t0,self._tend,self.len)

#
# mean, trends and annual cycle
#


def get_mean(tarray):
    """
    Return the time mean of tarray.  
    """
    try: 
       tab=tarray.__array__
    except: 
       tab=tarray
    return N.array(tab.mean(0))

def demean(tarray):
    """Return the anomaly with respect to the mean."""
    mean = get_mean(tarray)
    narray=0.*tarray.__array__
    for it in range(tarray.len):
        narray[it,...]=tarray.__array__[it,...] - mean 
    return timearray(narray,tarray.freq,tarray._t0)


def get_trend(tarray):
    """
    Return the trend of tarray (unit/day). 
    
    method : linear regression 
         cf http://www.scipy.org/Cookbook/LinearRegression
    """
    (a_s,b_s,r,tt,stderr)=STS.linregress(tarray.time_axis,tarray.__array__)
    return a_s



def detrend(tarray):
    """ 
    Return a detrended tarray.
    
    method : preserves the time mean.
    """
    slope =get_trend(tarray)
    t=tarray.time_axis
    tm=t.mean()
    narray=0.*tarray.__array__
    for it in range(tarray.len):
        narray[it,...]=tarray.__array__[it,...] - slope*(t[it]-tm)
    return timearray(narray,tarray.freq,tarray._t0)



def get_mean_annual_cycle(tarray):
    """
    Return the mean annual cycle as derived from data 
    ie a 1 year long timearray instance. 
    """
    if tarray.freq=='yr':
       print 'This array is a yearly average.'
       return
    if not(_is_integer_yrs(tarray)):
       print 'get_mean_annual_cycle requires an integer number of years.'
    #
    npy=tarray._npy
    annualcycle=0.*tarray.__array__[0:npy,...]
    for it in range(npy):
        annualcycle[it,...]=tarray.__array__[it::npy,...].mean(0)
    #
    return timearray(annualcycle,tarray.freq)



def _is_integer_yrs(tarray):
    """
    Test the length of the tarray.time_axis.  
    """ 
    mod=N.mod(tarray.len,tarray._npy)
    if mod==0: 
       test=True
    else:
       test=False
    return test 



def get_smooth_annual_cycle(tarray):
    """
    Return a smoothed annual cycle derived from tarray.
    """
    nfilter={'5d':3}
    nfilt=nfilter[tarray.freq] # pour sortie a 5jours uniquement
    m_annualcycle=get_mean_annual_cycle(tarray) 
    s_annualcycle=ND.gaussian_filter1d(m_annualcycle.__array__,nfilt,0,0,None,'wrap',0.0)
    s_annualcycle-=s_annualcycle.mean(0)
    return timearray(s_annualcycle,tarray.freq)



def deseasoned(tarray):
    """
    Substract the smoothed annual_cyle.
    """
    nyear=N.int(tarray.len/tarray._npy)
    npy=tarray._npy
    acycle=get_smooth_annual_cycle(tarray)()
    nd=0.*tarray.__array__
    for it in range(nyear):
        nd[it*npy:(it+1)*npy,...]=\
           tarray.__array__[it*npy:(it+1)*npy,...]-acycle[...]
    return timearray(nd,tarray.freq,tarray._t0)

#
# averaging
#


def y5d_to_ymthly(tarray):
    """
    Return tarray averaged monthly.
    method : the loop should be vectorized... 
    """
    # test 
    if not(tarray.freq=='5d'):
       print "This is not a 5 day average array."
    if not(N.int(tarray.len/tarray._npy)==1):
       print "This is not a 1 year long timearray."

    # define
    npm=[6]*12 # number of 5 days averages attributed to each month.
    nshift=6 # month at the beginning of which the supplementary 5d is inserted.
    nmonths=() # this tuple will contain the indices of 5d averaged for each month.
    for j in range(12):
        ideb=j*npm[j]
        if j>=nshift-1:
           ideb+=1
        nmonths+=(range(ideb,ideb+npm[j]),)

    # proceed
    imonth=0
    tabave=0.*tarray.__array__[0:12,...]
    for nmonth in nmonths:
        for i5d in nmonth:
            tabave[imonth,...]+=tarray.__array__[i5d,...]
        tabave[imonth,...]/=npm[imonth]
        imonth+=1
    return timearray(tabave,'mthly',tarray._t0)

#
# linear filters
#

def high_passed(tarray,Tcut):
    """
    Return a high passed tarray. 

    input : Tcut (in tarray.time_unit)
    """
    freq=_Tcut_to_freq(tarray,Tcut)
    hparray=Lanczosed(tarray.__array__,freq,freq,'hp')
    return  timearray(hparray,tarray.freq,tarray._t0)   



def low_passed(tarray,Tcut):
    """
    Return a low passed tarray.

    input : Tcut (in tarray.time_unit)
    """
    freq=_Tcut_to_freq(tarray,Tcut)
    lparray=Lanczosed(tarray.__array__,freq,freq,'lp')
    return  timearray(lparray,freq=tarray.freq,t0=tarray._t0)



def band_passed(tarray,Tmin,Tmax):
    """
    Return a high passed tarray.

    input : Tcut (in tarray.time_unit)
    """
    fmin=_Tcut_to_freq(tarray,Tmax)
    fmax=_Tcut_to_freq(tarray,Tmin)
    bparray=Lanczosed(tarray.__array__,fmin,fmax,'bp')
    return  timearray(bparray,tarray.freq,tarray._t0)


def Lanczosed(array,freq1,freq2,window='bp'):
    """
    Apply a multivariate Lanczos filter to array.
    
    method : Duchon (1979)
    input : freq1,freq2 (in inverse time steps).
    """
    filt=LCZ.LanczosFilter(window,freq1,freq2)
    nf=filt.length
    farray=0.*array + mval
    for it in range(len(array)):
        filted=filt.getfiltered(array[it,...])
        if filted:
           farray[it-nf/2,...]=filted
    filt.reset()
    return farray


def _Tcut_to_freq(tarray,Tcut):
   """
   Return the frequency corresponding to Tcut.
   unit : inverse time step.
   """ 
   Tsample=tarray._dps
   return Tsample*1./Tcut 
