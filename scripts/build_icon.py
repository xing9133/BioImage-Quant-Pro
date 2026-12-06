"""Generate original simple program icon, no external assets."""
from PIL import Image,ImageDraw
im=Image.new("RGBA",(256,256),(0,0,0,0));d=ImageDraw.Draw(im)
d.rounded_rectangle((8,8,248,248),radius=52,fill="#14263b")
for x,y,r in ((86,88,34),(168,103,27),(110,174,30)):
    d.ellipse((x-r,y-r,x+r,y+r),outline="#70d2d4",width=9)
    d.ellipse((x-9,y-9,x+9,y+9),fill="#70d2d4")
im.save("app.ico",sizes=[(16,16),(32,32),(48,48),(64,64),(128,128),(256,256)])
