                                                                              

                                                                          
                                                                          
                                                                             
   
from dataclasses import dataclass
from pathlib import Path
import math, struct, zlib

@dataclass
class Numeric:
    shape: tuple
    data: tuple
    logical: bool=False
    def scalar(self):
        if len(self.data)!=1:raise ValueError(f'Not scalar: {self.shape}')
        return self.data[0]
    def rows(self):
        if len(self.shape)!=2:raise ValueError(f'Not 2D: {self.shape}')
        m,n=self.shape
        return [[self.data[i+m*j] for j in range(n)] for i in range(m)]
    def vector(self):
        if sum(d>1 for d in self.shape)>1:raise ValueError(f'Not vector: {self.shape}')
        return list(self.data)

@dataclass
class Opaque:
    matlab_class: int

def _elements(buf,endian='<'):
    pos=0
    while pos+8<=len(buf):
        tag=struct.unpack_from(endian+'I',buf,pos)[0]
        if tag==0:
            if all(b==0 for b in buf[pos:]):return
            pos+=1;continue
        small=tag>>16
        if small:
            kind=tag&65535
            if small>4:raise ValueError(f'Invalid small MAT tag {tag} at {pos}')
            yield kind,buf[pos+4:pos+4+small]
            pos+=8
        else:
            kind=tag;n=struct.unpack_from(endian+'I',buf,pos+4)[0]
            if pos+8+n>len(buf):raise ValueError('Truncated MAT element')
            yield kind,buf[pos+8:pos+8+n]
            pos+=8+n
            if kind!=15:pos=(pos+7)//8*8

_formats={1:'b',2:'B',3:'h',4:'H',5:'i',6:'I',7:'f',9:'d',12:'q',13:'Q',16:'B',17:'H',18:'I'}
def _nums(kind,data,endian):
    if kind not in _formats:raise ValueError(f'Unsupported numeric MAT type {kind}')
    f=_formats[kind];n=struct.calcsize(f)
    if len(data)%n:raise ValueError('Invalid numeric byte length')
    return struct.unpack(endian+str(len(data)//n)+f,data)

def _matrix(buf,endian):
    if not buf:return '',Numeric((0,0),())
    parts=iter(_elements(buf,endian));kind,flags=next(parts);bits=int(_nums(kind,flags,endian)[0]);cls=bits&255
                                                                              
    if cls==17:return '',Opaque(cls)
    kind,dims=next(parts);shape=tuple(int(x) for x in _nums(kind,dims,endian))
    kind,name=next(parts);name=bytes(name).decode('utf-8',errors='strict');count=math.prod(shape)
    if cls in (3,5,16):return name,Opaque(cls)
    if cls==2:
        kind,value=next(parts);width=int(_nums(kind,value,endian)[0]);kind,value=next(parts)
        if width<=0:raise ValueError('Invalid struct field width')
        fields=[value[i:i+width].split(b'\0',1)[0].decode('utf-8') for i in range(0,len(value),width)]
        result=[]
        for _ in range(count):
            row={}
            for field in fields:
                t,b=next(parts)
                if t!=14:raise ValueError('Expected nested struct matrix')
                row[field]=_matrix(b,endian)[1]
            result.append(row)
        return name,result[0] if count==1 else result
    if cls==1:
        values=[]
        for _ in range(count):
            kind,value=next(parts)
            if kind!=14:raise ValueError('Expected cell matrix')
            values.append(_matrix(value,endian)[1])
        return name,values
    if cls==4:
        try:kind,value=next(parts)
        except StopIteration:return name,''
        if kind==16:return name,value.decode('utf-8')
        return name,''.join(chr(v) for v in _nums(kind,value,endian))
    if cls not in range(6,16):return name,Opaque(cls)
    if not count:return name,Numeric(shape,(),bool(bits&512))
    kind,value=next(parts);values=_nums(kind,value,endian)
    if len(values)!=count:raise ValueError('Numeric shape mismatch')
    if bits&2048:raise ValueError('Complex numeric audit field is unsupported')
    return name,Numeric(shape,tuple(bool(x) for x in values) if bits&512 else values,bool(bits&512))

def load(path,names=None):
    path=Path(path)
    if path.stat().st_size>128*1024**2:raise ValueError('Audit MAT file exceeds 128 MiB safety limit')
    raw=path.read_bytes()
    if len(raw)<128 or raw[:6]!=b'MATLAB':raise ValueError('Not a MATLAB level-5 file')
    endian={'IM':'<','MI':'>'}.get(raw[126:128].decode('ascii'))
    if endian is None:raise ValueError('Unknown MAT byte order')
    result={}
    def consume(data):
        for kind,body in _elements(data,endian):
            if kind==15:
                dec=zlib.decompressobj();unpacked=dec.decompress(body,128*1024**2+1)
                if len(unpacked)>128*1024**2 or not dec.eof:raise ValueError('Compressed MAT payload exceeds audit limit')
                consume(unpacked)
            elif kind==14:
                name,value=_matrix(body,endian)
                if name and (names is None or name in names):result[name]=value
            else:raise ValueError(f'Unsupported top-level MAT element {kind}')
    consume(raw[128:])
    if names is not None and set(names)-result.keys():raise ValueError(f'Missing variables: {set(names)-result.keys()}')
    return result

def scalar(value):
    if not isinstance(value,Numeric):raise ValueError('Requested field is not numeric')
    return value.scalar()
def vector(value):
    if not isinstance(value,Numeric):raise ValueError('Requested field is not numeric')
    return value.vector()
def rows(value):
    if not isinstance(value,Numeric):raise ValueError('Requested field is not numeric')
    return value.rows()
