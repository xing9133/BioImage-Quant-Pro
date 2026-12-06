"""Bounded viewport mapping shared by annotation tools."""
from dataclasses import dataclass
@dataclass(frozen=True)
class View:
    x:float;y:float;scale:float;width:int;height:int
    def point(self,x,y):
        a=(x-self.x)/self.scale;b=(y-self.y)/self.scale
        return (int(a),int(b)) if 0<=a<self.width and 0<=b<self.height else None
    def crop(self,cw,ch):
        left,top=max(0.,-self.x/self.scale),max(0.,-self.y/self.scale)
        right,bottom=min(self.width,(cw-self.x)/self.scale),min(self.height,(ch-self.y)/self.scale)
        return (left,top,right,bottom) if right>left and bottom>top else None
def viewport(w,h,cw,ch,zoom=1.,pan=(0.,0.)):
    s=min(max(1,cw-12)/w,max(1,ch-12)/h)*zoom
    return View(cw/2+pan[0]-w*s/2,ch/2+pan[1]-h*s/2,s,w,h)
