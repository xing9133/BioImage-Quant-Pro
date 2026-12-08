"""Deterministic instance edits, preserving eligible ROI and other objects.
A split removes a user-drawn narrow cut; a merge requires 8-connected union.
No invented pixels to bridge disconnected objects.
"""
import numpy as np
from scipy import ndimage as ndi

def edit_instance(labels,region,operation,first,second=None,radius=1):
    a=np.asarray(labels);valid=np.asarray(region,dtype=bool)
    if a.ndim!=2 or a.shape!=valid.shape or a.dtype.kind not in "iu" or np.any(a<0) or np.any((a>0)&~valid):
        raise ValueError("Invalid label plane or ROI")
    if a.size>16000000 or int(a.max())>=1000000:raise ValueError("Instance edit exceeds size/ID budget")
    def point(p):
        if p is None or len(p)!=2 or any(not isinstance(v,(int,np.integer)) for v in p):raise ValueError("Select native integer pixel")
        x,y=map(int,p)
        if not (0<=y<a.shape[0] and 0<=x<a.shape[1] and valid[y,x]):raise ValueError("Point outside eligible ROI")
        return x,y
    x,y=point(first);i=int(a[y,x]);out=a.copy()
    if not i:raise ValueError("Select a foreground instance")
    if operation=="delete":
        out[a==i]=0;return out
    x2,y2=point(second)
    if operation=="merge":
        j=int(a[y2,x2])
        if not j or j==i:raise ValueError("Select a second distinct instance")
        union=(a==i)|(a==j)
        if ndi.label(union,structure=np.ones((3,3),bool))[1]!=1:raise ValueError("Only touching instances can merge; disconnected objects remain separate")
        out[a==j]=i;return out
    if operation!="split":raise ValueError("Unknown instance edit")
    if type(radius) is not int or not 1<=radius<=20:raise ValueError("Cut radius must be 1–20 pixels")
    if (x,y)==(x2,y2):raise ValueError("Draw a nonzero cut across the selected instance")
    # First click selects target; second/third UI clicks define the cut.
    return split_instance(a,valid,i,(x,y),(x2,y2),radius)

def split_instance(labels,region,ident,start,end,radius=1):
    a=np.asarray(labels);valid=np.asarray(region,dtype=bool)
    if a.ndim!=2 or a.shape!=valid.shape or a.dtype.kind not in "iu" or np.any(a<0) or np.any((a>0)&~valid) or a.size>16000000 or int(a.max())>=1000000:raise ValueError("Invalid label plane or ROI")
    if type(radius) is not int or not 1<=radius<=20:raise ValueError("Cut radius must be 1–20 pixels")
    if not isinstance(ident,(int,np.integer)) or ident<=0 or not np.any(a==ident):raise ValueError("Unknown target instance")
    for p in (start,end):
        if len(p)!=2 or any(not isinstance(v,(int,np.integer)) for v in p) or not (0<=p[0]<a.shape[1] and 0<=p[1]<a.shape[0]):raise ValueError("Cut endpoints must be image pixels")
    if start==end:raise ValueError("Cut must have nonzero length")
    from .assay_review import paint_segment
    mask=a==ident;cut=mask.astype(np.uint8)
    paint_segment(cut,valid,start,end,radius,0)
    cc,n=ndi.label(cut>0,structure=np.ones((3,3),bool))
    if n<2:raise ValueError("Cut did not separate the instance; redraw across its full width")
    if n>20 or int(a.max())+n-1>=1000000:raise ValueError("Cut produced too many fragments")
    out=a.copy();out[mask]=0
    counts=np.bincount(cc.ravel());counts[0]=0
    keep=int(np.argmax(counts));out[cc==keep]=ident
    nxt=int(a.max())+1
    for j in range(1,n+1):
        if j!=keep:out[cc==j]=nxt;nxt+=1
    return out

class EditHistory:
    """Bounded whole-plane undo/redo. One stroke counts as one transaction."""
    def __init__(self,budget=128*1024*1024,max_steps=10):
        self.budget=budget;self.max_steps=max_steps;self.undo_stack=[];self.redo_stack=[]
    def _append(self,stack,name,a):
        if a.nbytes>self.budget:stack.clear();return
        stack.append((name,a))
        while len(stack)>self.max_steps or sum(v.nbytes for _,v in stack)>self.budget:stack.pop(0)
    def record(self,name,previous):
        self.redo_stack.clear();self._append(self.undo_stack,name,previous)
    def undo(self,labels):
        if not self.undo_stack:return None
        name,a=self.undo_stack.pop();self._append(self.redo_stack,name,labels[name]);labels[name]=a;return name
    def redo(self,labels):
        if not self.redo_stack:return None
        name,a=self.redo_stack.pop();self._append(self.undo_stack,name,labels[name]);labels[name]=a;return name
