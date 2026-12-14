"""Independent spherical-ray model used to seed OpticStudio. Units are mm."""
import numpy as np

RADII = np.array([114.643,-114.643,-25.,60.,59.274,-59.274,97.438,-97.438])
GAPS = np.array([[54.25795,58.46550,13.15525],[68.61195,38.76450,18.50225],[72.36995,22.38050,31.12825]])
FIELDS = np.array([[0,19.290,26.334],[0,9.926,13.901],[0,6.654,9.369]])
TARGETS = np.array([50.,100.,150.])
WAVES = np.array([.4861,.5876,.6563])
GLASS = [4.,2.,4.,4.]
BACK = 50.75415
SPAN = GAPS[0].sum()
PUPIL = np.array([[0,0],[0,1],[0,-1],[1,0],[-1,0],[0,.55],[0,-.55],[.55,0],[-.55,0]])
PUPIL = np.vstack([PUPIL, .66 * np.array([[1,1],[1,-1],[-1,1],[-1,-1]])])

def index(w):
    b = np.array([1.03961212,.231792344,1.01046945])
    c = np.array([.00600069867,.0200179144,103.560653])
    w2 = np.asarray(w)[...,None]**2
    return np.sqrt(1 + np.sum(b*w2/(w2-c), axis=-1))

def first_order(curv, gaps, n):
    """Propagate parallel unit-height input using reduced slope n*u."""
    y, u = 1., 0.
    for i, c in enumerate(curv):
        change = n-1 if i % 2 == 0 else 1-n
        u = u - change*c*y
        if i < 7:
            d = GLASS[i//2]/n if i % 2 == 0 else gaps[i//2]
            y = y+d*u
    return -1/u, -y/u

def trace(curv, gaps, fields, pupil, waves, back=BACK):
    """Return detector intersections plus signed ray feasibility margins."""
    theta = np.deg2rad(fields)[:,None,None]
    shape = (len(fields),len(waves),len(pupil))
    n = index(waves)[None,:,None]
    direction = np.zeros((*shape,3))
    direction[...,1] = np.sin(theta)
    direction[...,2] = np.cos(theta)
    pos = np.zeros_like(direction)
    pos[...,:2] = 5*pupil
    vertices = np.r_[0,np.cumsum(np.column_stack((GLASS[:3],gaps)).ravel()),0.]
    vertices[7] = vertices[6]+GLASS[3]
    margins = []
    for i,c in enumerate(curv):
        local = pos.copy()
        local[...,2] -= vertices[i]
        # Solve c*s^2 + 2*(c*p.d-dz)*s + c*p.p-2*pz=0.
        b = direction[...,2] - c*np.sum(local*direction,axis=-1)
        q = c*np.sum(local*local,axis=-1)-2*local[...,2]
        disc = b*b-c*q
        step = np.where((disc>0)&(b+np.sqrt(np.maximum(disc,0))>1e-6), q/np.maximum(b+np.sqrt(np.maximum(disc,0)),1e-6), -local[...,2]/direction[...,2].clip(.1)).clip(-30,200)
        margins.extend([disc, step+.001 if i else np.ones(shape)])
        pos += step[...,None]*direction
        local = pos.copy()
        local[...,2] -= vertices[i]
        normal = -c*local
        normal[...,2] += 1
        normal /= np.linalg.norm(normal,axis=-1,keepdims=True).clip(1e-10)
        eta = 1/n if i%2==0 else n
        dot = np.sum(direction*normal,axis=-1)
        k = 1-eta**2*(1-dot**2)
        margins.extend([dot,k])
        direction = eta[...,None]*direction + (
            np.sqrt(np.maximum(k,1e-10))-eta*dot)[...,None]*normal
        direction /= np.linalg.norm(direction,axis=-1,keepdims=True).clip(1e-10)
    margins.append(direction[...,2])
    distance = (vertices[7]+back-pos[...,2])/direction[...,2].clip(.08)
    return (pos+distance[...,None]*direction)[...,:2], np.array(margins)

def gaps_from_parameters(parameters):
    pair = np.asarray(parameters).reshape(-1,2)
    return np.column_stack((pair,SPAN-pair.sum(axis=1)))


