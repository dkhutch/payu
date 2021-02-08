#!/usr/bin/env python
#
"""
Define some plotting tools for 1D and 2D 
arrays. 

method : wrap pylab routines.

"""


_version='1.2'
_author='J. Le Sommer, CNRS'
_dev = """
       - calendar for vs_time
       - songer a pyNgl...
       - include  **kwargs
       - bug in linestyle control in contour
       """


from matplotlib.toolkits.basemap import Basemap
import pylab as p
import numarray
import numpy as N
from PyDom import timeutils
from PyDom import eos,miscutils

aconv=numarray.array # only for old python+numpy...

p.rc('text', usetex=True) # allow Latex format (use r"{blabla}")

# 1D variables 
##############

def vs_time(tarray,ymin=None,ymax=None,show=True):
    sp=1.25
    sm=1.25
    # format
    if not(tarray(0).shape==()):
       print 'Only for 1D timearrays.'
    # proceed
    xx=numarray.array(tarray.time_axis)
    yy=numarray.array(tarray())
    if ymin is None:
       ymin=sm*yy.min()
    if ymax is None:
       ymax=sp*yy.max()
    ax=[xx.min(),xx.max(),ymin,ymax]
    xlabel=tarray.time_unit
    # plot
    p.plot(xx,yy)
    p.axis(ax)
    p.xlabel(xlabel) 
    p.grid('on')
    if show:
       p.show()

def vs_depth(var,dom,min=None,max=None,grid="T",type=None,show=True,**kwargs):
    sp=1.25
    sm=1.25
    if grid=="T":
       depth=dom.depthT
    elif grid=='W':
       depth=dom.depthW
    else:
       print "unknown grid type"
    # obsolete ... 
    if type is None:
       ptype='-'
    else: 
       ptype=type 
    #
    yy=numarray.array(-depth)
    xx=numarray.array(var)
    if min is None: 
       xmin = sm * xx.min()
    else: 
       xmin=min
    if max is None: 
       xmax = sp * xx.max()
    else: 
       xmax = max
    ax=[xmin,xmax,yy.min(),yy.max()]
    ylabel="depth (m)"
    # plot
    #p.plot(xx,yy,ptype)
    p.plot(xx,yy,**kwargs)
    p.axis(ax)
    p.ylabel(ylabel)
    p.grid('on')
    if show:
       p.show()


# 2D plots
#########

def get_uv2D(dom,u,v,z0,grid='t'):
    #
    ugrd, vgrd = uv4grd(dom,u,v,grid)
    u2D = get_z(ugrd,dom,z0)
    v2D = get_z(vgrd,dom,z0)
    return u2D,v2D


## grid plot

def grid2D(var,min,max,shading='flat',show=True):
    #
    p.pcolor(aconv(var),vmin=min,vmax=max,shading=shading)
    p.colorbar()
    if show:
       p.show()


## maps 

# polar projection

def polar_z(dom,q,z0,min,max,grid='t',show=True):
    # 
    q2D=get_z(q,dom,z0)
    polar(dom,q2D,min,max,grid)

def polar(dom,q,min,max,grid='t',show=True):
    #
    map = map_polar(dom)
    baseplot(dom,q,min,max,map,grid=grid,show=show)

def quiver_polar(dom,u,v,z0,grid='t',show=True):
    #
    ugrd, vgrd = uv4grd(dom,u,v,grid)
    u2D = get_z(ugrd,dom,z0)
    v2D = get_z(vgrd,dom,z0)
    map = map_polar(dom)
    basequiver(dom,u2D,v2D,map,grid,fix_polar=True,show=show)

def map_polar(dom):
    lon = N.mod(dom.glamt+180,360)-180
    map = Basemap(projection='spstere',\
             boundinglat=-30,lon_0=lon.mean(),\
             resolution='l',area_thresh=1000.)
    return map

# basic 

def plot2D_z(dom,q,z0,min,max,title=None,grid='t',show=True):
    # 
    q2D = get_z(q,dom,z0)
    if title is None:
       title='z = %s m' % z0
    else:
       title+=' at z = %s m' % z0
      
    plot2D(dom,q2D,min,max,title=title,grid=grid,show=show)

def plot2D(dom,q,min,max,title=None,grid='t',show=True):
    #
    map = map_2D(dom)
    baseplot(dom,q,min,max,map,title=title,grid=grid,show=show)


def quiver2D(dom,u,v,z0,grid='t',title=None,show=True):
    #
    #ugrd, vgrd = uv4grd(dom,u,v,grid)
    #u2D = get_z(ugrd,dom,z0)
    #v2D = get_z(vgrd,dom,z0)
    u2D,v2D = get_uv2D(dom,u,v,z0,grid=grid)
    map = map_2D(dom)
    basequiver(dom,u2D,v2D,map,grid,fix_polar=False,show=show)
    if title is None:
       title='z = %s m' % z0
    else:
       title+=' at z = %s m' % z0
    p.title(title)

def map_2D(dom):
    lat = dom.gphit
    lon = N.mod(dom.glamt+180,360)-180
    map = Basemap(boundinglat=-30,resolution='l',area_thresh=1000.,\
          llcrnrlon=lon.min() ,llcrnrlat=lat.min(),\
          urcrnrlon=lon.max() , urcrnrlat=lat.max(),\
          suppress_ticks=False,\
          #projection='laea',lat_ts=lat.mean(),\
          lat_0=lat.mean(),lon_0=lon.mean())
    return map

# lambert conical conformal 

def lcc_z(dom,q,z0,min,max,grid='t',show=True):
    #
    q2D=get_z(q,dom,z0)
    lcc(dom,q2D,min,max,grid,show)

def lcc(dom,q,min,max,grid='t',show=True):
    #
    map = map_lcc(dom)
    baseplot(dom,q,min,max,map,grid=grid,show=show)

def quiver_lcc(dom,u,v,z0,grid='t',show=True):
    #
    ugrd, vgrd = uv4grd(dom,u,v,grid)
    u2D = get_z(ugrd,dom,z0)
    v2D = get_z(vgrd,dom,z0)
    map = map_lcc(dom)
    basequiver(dom,u2D,v2D,map,grid,fix_polar=False,show=show)


def map_lcc(dom):
    lat = dom.gphit
    lon = N.mod(dom.glamt+180,360)-180
    map = Basemap(boundinglat=-30,resolution='l',area_thresh=1000.,\
          llcrnrlon=lon.min() ,llcrnrlat=lat.min(),\
          urcrnrlon=lon.max() , urcrnrlat=lat.max(),\
          projection='lcc',lat_0=lat.mean(),lon_0=lon.mean())
    return map

# orthogonal projection 

def ortho_z(dom,q,z0,min,max,grid='t',show=True):
    #
    q2D=get_z(q,dom,z0)
    ortho(dom,q2D,min,max,grid,show)

def ortho(dom,q,min,max,grid='t',show=True):
    #
    map = map_ortho(dom)
    baseplot(dom,q,min,max,map,grid=grid,show=show)

def quiver_ortho(dom,u,v,z0,grid='t',show=True):
    #
    ugrd, vgrd = uv4grd(dom,u,v,grid)
    u2D = get_z(ugrd,dom,z0)
    v2D = get_z(vgrd,dom,z0)
    map = map_ortho(dom)
    basequiver(dom,u2D,v2D,map,grid,fix_polar=False,show=show)


def map_ortho(dom):
    lat = dom.gphit
    lon = N.mod(dom.glamt+180,360)-180
    map = Basemap(boundinglat=-30,resolution='l',area_thresh=1000.,\
          llcrnrlon=lon.min() ,llcrnrlat=lat.min(),\
          urcrnrlon=lon.max() , urcrnrlat=lat.max(),\
          projection='ortho',lat_0=lat.mean(),lon_0=lon.mean())
    return map


# core 2D plot routines

def mapplot(map):
    """Plot the map."""
    #
    map.drawcoastlines()
    map.drawcountries()
    map.fillcontinents(color='coral')
    map.drawmapboundary()
    map.drawmeridians(p.arange(-180,180,10))
    map.drawparallels(p.arange(-90,90,10))


def get_xy(dom,map,grid='t'):
    #
    lons,lats = lonslats(dom,grid)
    x,y = map(lons,lats)
    return x,y

def lonslats(dom,grid='t'):
    #
    if grid=='t':
       glam=N.mod(dom.glamt+180,360)-180
       gphi=dom.gphit
    elif grid=='fw' or grid=='f':
       glam=N.mod(dom.glamf+180,360)-180
       gphi=dom.gphif
    else:
       print 'default grid T only'
    #
    lats=numarray.array(gphi)
    lons=numarray.array(glam)
    return lons,lats 


def baseplot(dom,q,min,max,map,title=None,grid='t',colorbar=True,show=True):
    #
    mapplot(map)
    #
    x,y = get_xy(dom,map,grid)
    #
    Z=numarray.array(aconv(q))
    CS=map.pcolor(x,y,Z,vmin=min,vmax=max)
    CS.set_linewidth(0)
    #p.colorbar(shrink=0.8) # for gridNATL4.eps
    if colorbar:
       p.colorbar()
    #
    if not(title is None):
       p.title(title)
    #
    if show:
       p.show()

def basecontour(dom,q,map,v=None,title=None,grid='t',show=True,**kwargs):
    #
    mapplot(map)
    #
    x,y = get_xy(dom,map,grid)
    #
    Z=numarray.array(aconv(q))
    X=N.array(x)
    Y=N.array(y)
    if v is None: 
       map.contour(X,Y,Z,**kwargs)
    else: 
       V= N.array(v)
       map.contour(X,Y,Z,V,**kwargs)
    #CS=map.contour(x,y,Z,**kwargs)
    #CS.set_linewidth(0)
    #
    if not(title is None):
       p.title(title)
    #
    if show:
       p.show()



def basequiver(dom,ugrd,vgrd,map,grid='t',title=None,fix_polar=False,show=True,msk_value=1.E10):
    #
    print "Use a local Bug Fix for matplotlib.toolkits.Basemap.quiver()."
    #
    mapplot(map)
    #
    ugrd[N.where(abs(ugrd)>=msk_value)]=0.
    vgrd[N.where(abs(vgrd)>=msk_value)]=0.
    #
    U=numarray.array(aconv(ugrd))
    V=numarray.array(aconv(vgrd))
    #
    lons,lats = lonslats(dom,grid)
    up,vp,xp,yp = map.rotate_vector(U,V,lons,lats,returnxy=True)
    #xp,yp = get_xy(dom,map,grid)
    #print fix_polar
    if fix_polar:
       map.quiver(xp,yp,up,vp)
    else: 
       map.quiver(xp,yp,-up,-vp)
    #
    if not(title is None):
       p.title(title)    
    #
    if show:
       p.show()

## slice
    
def slice_yz(q,dom,lam0,min,max,grid='t',shading='flat',show=True):

   if grid=='t':
      glam=dom.glamt
      gphi=dom.gphit
      depth=dom.depthT
   else:
      print 'default grid T only'
      return 

   lam=glam[1,:]

   # seek the slicing index
   try:
      if dom.config=='ORCA2':
         ilam=N.int(N.where(N.abs(lam-lam0)<1)[0])
      elif dom.config=='ORCA025':
         ilam=N.int(N.where(N.abs(lam-lam0)<0.25)[0])
   except:
      print 'longitude not found in glam'
      return

   # create some arrays ...
   qt=q[...,ilam]
   taby=yz_stretch(gphi[:,ilam],qt.shape)
   tabz=yz_spread(depth,qt.shape)
 
   # plot
   p.pcolor(numarray.array(taby),-numarray.array(tabz),\
             aconv(qt),vmin=min,vmax=max,shading=shading)
   p.colorbar();
   ymin=N.min(taby);ymax=N.max(taby)
   zmin=-N.max(tabz);zmax=-N.min(tabz) 
   p.axis([ymin,ymax,zmin,zmax ])
   p.xlabel('latitude (degree)')
   p.ylabel('depth (m)')
   title = 'longitude = %s' % lam0
   p.title(title)
   if show:
      p.show()



def slice_xz(q,dom,lat0,min,max,grid='t',shading='flat',show=True):

   if grid=='t':
      glam=dom.glamt
      gphi=dom.gphit
      depth=dom.depthT
   else:
      print 'default grid T only'
      return 

   lat=gphi[:,1]

   # seek the slicing index
   test=N.abs(lat-lat0)
   m=test.min()
   ilat=N.int(N.where(test==m)[0])
   if test[ilat]>5:
      print 'latitude not found in gphi'
      return

   # create some arrays ...
   qt=q[...,ilat,:]
   tabx=yz_stretch(glam[ilat,:],qt.shape)
   tabz=yz_spread(depth,qt.shape)
 
   # plot
   p.pcolor(numarray.array(tabx),-numarray.array(tabz),\
             aconv(qt),vmin=min,vmax=max,shading=shading)
   p.colorbar();
   xmin=N.min(tabx);xmax=N.max(tabx)
   zmin=-N.max(tabz);zmax=-N.min(tabz) 
   p.axis([xmin,xmax,zmin,zmax ])
   p.xlabel('longitude (degree)')
   p.ylabel('depth (m)')
   title = 'latitude = %s' % lat0
   p.title(title) 
   if show:
      p.show()


# scatter et al...
####################



def scatter(var1,var2,marker='s',msk_value=1.E20,show=True):
    """Return a scatterplot of var1 vs var2."""
    mvar1 = (var1[N.not_equal(var1,msk_value)])
    mvar2 = (var2[N.not_equal(var2,msk_value)])
    if not(mvar1.size==mvar2.size):
       print 'incompatible masks'
       return
    p.scatter(mvar1,mvar2,marker=marker)
    p.grid('on')
    if show:
       p.show()

def diagTS(dom,T,S,condition=None,P=None,n=0,size=16,axis=None,show=True):
    """Plot a T-S diagram with sigma_n isocontours."""
    nt=20.
    ns=20.
    nsig=10
    if condition is None: 
       space = N.where(dom.tmask==1.)
    else:
       space = N.where(condition*dom.tmask==1.)
    t=T[space]
    s=S[space]
    if P is None: 
       ps=dom.depthT_3D[space]
    else: 
       ps=P[space]
    #z=dom.depthT_3D[space]
    #sig =lamdda t,s: eos.sigma_n(t,s,n)
    p.scatter(s,t,size,-ps)
    p.colorbar()
    p.hold('on')
    if axis is None: 
       smin,smax,tmin,tmax=p.axis()
    else:
       smin,smax,tmin,tmax=axis
       p.axis(axis)
    #
    grd=miscutils.Grid2D(smin,smax,(smax-smin)/ns,tmin,tmax,(tmax-tmin)/nt)
    ss=grd.xcoort;tt=grd.zcoort
    sign = eos.sigma_n(tt,ss,n)    
    ctrs=p.contour(ss,tt,sign,nsig,colors='k',linewidth=2)
    p.clabel(ctrs,fontsize=10,inline=True,fmt='%2.2f')
    p.xlabel('salinity (psu)',fontsize=16)
    p.ylabel('potential temperature (degree C)',fontsize=16)
    p.title(r"$\theta$-S diagram",fontsize=20)
    if show:
       p.show()

   

# histograms
#############################
 

def hist(var,condition=None,mask_val=1E20,bins=50,log=False,show=True):
    """Basic histogram..."""
    if condition is None:
       space = N.where(N.abs(var)<mask_val)
    else:
       space = N.where(condition*(N.abs(var)<mask_val))
    mvar = var[space]
    p.hist(aconv(mvar),bins,log)
    p.grid('on')
    if show:
       p.show()

    

# miscelaneous utilitaries 
############################



def get_z(q,dom,z0):
    # seek jk
    jk=N.int(N.where(N.abs(dom.depthT-z0)/dom.e3t<0.5)[0])
    return q[jk,...]


def flip_k(q):
   """
   Return q with the first axis flipped. 
   """
   # should be ported to FORTRAN
   qt=N.zeros(q.shape)
   jpk=len(q)
   for jk in xrange(jpk):
       qt[jk,...]=q[jpk-1-jk]

   return qt

def yz_stretch(q,shape):
   """
   Return a 2D array filled with q for each k.
   """
   # should be ported to FORTRAN
   jpk=shape[0]
   jpj=shape[1]
   tab=N.zeros(shape)
   for jk in xrange(jpk):
      tab[jk,:]=q
   return tab 

def yz_spread(q,shape):
   """
   Return a 2D array filled with q for each j.
   """
   # should be ported to FORTRAN
   jpk=shape[0]
   jpj=shape[1]
   tab=N.zeros(shape)
   for jj in xrange(jpj):
      tab[:,jj]=q
   return tab

def gridUxgridV_2_gridT(dom,vec):
    """
    Return vec interpolated on (grid T, grid T).
    input : U,V given on grid U, grid V
    method : as in dotC
    """
    mvec0=dom.set_mask(vec[0],dom.umask,0.)
    mvec1=dom.set_mask(vec[1],dom.vmask,0.)
    #
    vec0=dom.setBC(dom.m_i(mvec0),'i',1,msk_value=0.)
    vec1=dom.setBC(dom.m_j(mvec1),'j',1,msk_value=0.)
    #
    nvec0 = dom.set_mask(vec0, dom.tmask,0.)
    nvec1 = dom.set_mask(vec1, dom.tmask,0.)
    #
    return nvec0,nvec1

def gridVWxgridUW_2_gridFW(dom,vec):
    """
    Return vec interpolated on (grid fw, grid fw).
    input : FU, FV given on grid vw, grid uw
    """
    mvec0=dom.set_mask(vec[0],dom.vwmask,0.)
    mvec1=dom.set_mask(vec[1],dom.uwmask,0.)
    #
    vec0=dom.setBC(dom.m_i(mvec0),'i',1,msk_value=0.)
    vec1=dom.setBC(dom.m_j(mvec1),'j',1,msk_value=0.)
    #
    nvec0 = dom.set_mask(vec0, dom.fwmask, 0.)
    nvec1 = dom.set_mask(vec1, dom.fwmask, 0.)
    return vec0,vec1

def uv4grd(dom,u,v,grid='t'):
    if grid=='t':
       return gridUxgridV_2_gridT(dom,(u,v))
    if grid=='fw':
       return gridVWxgridUW_2_gridFW(dom,(u,v))
