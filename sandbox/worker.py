"""Container entrypoint: fixed binary input/output, no reference masks."""
import struct,sys,importlib.util
import numpy as np

def main():
    magic,h,w,mode=struct.unpack("<IIII",sys.stdin.buffer.read(16))
    if magic!=0x42495132 or mode not in (1,2,3):raise ValueError("Unsupported worker protocol")
    n=h*w
    if not 0<n<=4000000:raise ValueError("Pixel budget")
    size=n*({1:3,2:1,3:2}[mode]);raw=sys.stdin.buffer.read(size+n)
    if len(raw)!=size+n:raise ValueError("Input length")
    a=np.frombuffer(raw[:size],"<u2" if mode==3 else np.uint8).reshape((h,w,3) if mode==1 else (h,w)).copy()
    roi=np.frombuffer(raw[size:],np.uint8).reshape(h,w).astype(bool)
    spec=importlib.util.spec_from_file_location("candidate","/candidate.py")
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    result=np.asarray(module.segment(a,roi))
    if result.shape!=(h,w) or result.dtype.kind not in "iu" or np.any(result<0) or result.max(initial=0)>2147483647 or np.any((result>0)&~roi):raise ValueError("Invalid labels")
    sys.stdout.buffer.write(result.astype("<i4",copy=False).tobytes());sys.stdout.buffer.flush()
if __name__=="__main__":main()
