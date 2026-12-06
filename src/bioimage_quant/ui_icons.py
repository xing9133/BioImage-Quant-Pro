"""Original line icons; no third-party icon assets."""
from PIL import Image,ImageDraw,ImageTk
def icon(name,color="#29445a",size=18):
    im=Image.new("RGBA",(72,72));d=ImageDraw.Draw(im);w=5
    def line(points):d.line(points,fill=color,width=w,joint="curve")
    if name=="open":line([(9,53),(9,19),(30,19),(36,26),(63,26),(58,53),(9,53)])
    elif name=="save":
        d.rounded_rectangle((12,10,60,62),radius=5,outline=color,width=w);line([(23,10),(23,28),(48,28),(48,10)]);d.rectangle((24,41,48,61),outline=color,width=w)
    elif name=="add":
        d.rounded_rectangle((10,10,62,62),radius=9,outline=color,width=w);line([(36,21),(36,51)]);line([(21,36),(51,36)])
    elif name=="run":d.polygon([(21,13),(59,36),(21,59)],fill=color)
    elif name=="review":d.ellipse((10,10,62,62),outline=color,width=w);line([(22,36),(32,46),(51,25)])
    elif name=="preview":d.ellipse((7,18,65,54),outline=color,width=w);d.ellipse((27,27,45,45),fill=color)
    else:
        d.rounded_rectangle((12,10,60,62),radius=5,outline=color,width=w)
        for y in (23,36,49):line([(22,y),(50,y)])
    return ImageTk.PhotoImage(im.resize((size,size),Image.Resampling.LANCZOS))
