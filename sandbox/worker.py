"""Container entrypoint: fixed binary input/output, no reference masks."""
import struct,sys,importlib.util
import numpy as np

def main():
    h,w=struct.unpack("<II",sys.stdin.buffer.read(8))
    n=h*w
    if not 0<n<=4000000:raise ValueError("Pixel budget")
    raw=sys.stdin.buffer.read(n*4)
    if len(raw)!=n*4:raise ValueError("Input length")
    a=np.frombuffer(raw[:n*3],np.uint8).reshape(h,w,3).copy()
    roi=np.frombuffer(raw[n*3:],np.uint8).reshape(h,w).astype(bool)
    spec=importlib.util.spec_from_file_location("candidate","/candidate.py")
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    result=np.asarray(module.segment(a,roi))
    if result.shape!=(h,w) or result.dtype.kind not in "iu" or np.any(result<0) or result.max(initial=0)>2147483647 or np.any((result>0)&~roi):raise ValueError("Invalid labels")
    sys.stdout.buffer.write(result.astype("<i4",copy=False).tobytes());sys.stdout.buffer.flush()
if __name__=="__main__":main()
