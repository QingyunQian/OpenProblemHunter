"""Driver-only launcher. Executes the precompiled kernel once on one visible device."""
from ctypes import *
from pathlib import Path
import time
driver=CDLL('libcuda.so.1')
def go(name,*args):
    code=getattr(driver,'cu'+name)(*args)
    if code:raise RuntimeError(name,code)
go('Init',0)
dev=c_int()
go('DeviceGet',byref(dev),0)
context=c_void_p();module=c_void_p();fun=c_void_p()
go('CtxCreate_v2',byref(context),0,dev)
go('ModuleLoad',byref(module),b'batch.cubin')
go('ModuleGetFunction',byref(fun),module,b'run')
inp=Path('inputs.bin').read_bytes();out=create_string_buffer(32768)
p=c_uint64();q=c_uint64()
go('MemAlloc_v2',byref(p),c_size_t(len(inp)))
go('MemAlloc_v2',byref(q),c_size_t(len(out)))
go('MemcpyHtoD_v2',p,inp,c_size_t(len(inp)))
args=(c_void_p*2)(addressof(p),addressof(q))
t=time.perf_counter()
go('LaunchKernel',fun,2048,1,1,256,1,1,0,None,args,None)
go('CtxSynchronize')
print('One GPU launch in seconds',time.perf_counter()-t)
go('MemcpyDtoH_v2',out,q,c_size_t(len(out)))
go('CtxDestroy_v2',context)
Path('out.bin').write_bytes(out.raw)
