from ctypes import *
from pathlib import Path
s=CDLL('libnvrtc.so.12')
p=c_void_p()
assert s.nvrtcCreateProgram(byref(p),Path('batch.cu').read_bytes(),b'batch.cu',0,None,None)==0
opts=(c_char_p*1)(b'--gpu-architecture=sm_80')
ret=s.nvrtcCompileProgram(p,1,opts)
size=c_size_t()
s.nvrtcGetProgramLogSize(p,byref(size)); a=create_string_buffer(size.value); s.nvrtcGetProgramLog(p,a); print(a.value)
assert not ret
assert s.nvrtcGetCUBINSize(p,byref(size))==0
out=create_string_buffer(size.value);assert s.nvrtcGetCUBIN(p,out)==0
Path('batch.cubin').write_bytes(out.raw)
