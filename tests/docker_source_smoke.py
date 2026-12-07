"""Actual container execution: only synthetic data, no secrets."""
import sys,numpy as np
from bioimage_quant.source_studio import docker_predict,EXAMPLE
image=sys.argv[1]
rgb=np.full((40,40,3),235,np.uint8);rgb[5:10,8:13]=[130,80,135]
roi=np.ones((40,40),bool)
a=docker_predict(EXAMPLE,rgb,roi,image)
assert a.max()==1 and np.count_nonzero(a)==25
# Check network disabled, root filesystem read-only, non-root, no host data mount.
probe="""import os,socket,numpy as np
def segment(rgb, eligible):
    assert os.getuid()!=0
    assert not os.path.exists('/root/.ssh/id_rsa')
    try:
        open('/worker.py','w')
    except OSError:
        pass
    else:
        raise RuntimeError('writable root')
    s=socket.socket();s.settimeout(.5)
    try:
        s.connect(('1.1.1.1',443))
    except OSError:
        pass
    else:
        raise RuntimeError('network allowed')
    finally:
        s.close()
    return np.zeros(eligible.shape,np.int32)
"""
assert not docker_predict(probe,rgb,roi,image).any()
for source in ("def segment(rgb, eligible):\n    return rgb", "def segment(rgb, eligible):\n    while True: pass"):
    try:docker_predict(source,rgb,roi,image,timeout=5)
    except ValueError:pass
    else:raise AssertionError("Invalid/timeout candidate accepted")
print("DOCKER_SOURCE_SMOKE_PASS")
