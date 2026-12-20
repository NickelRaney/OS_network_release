function hex = array_hash(x)
% Canonical little-endian values in MATLAB column order.
x = x(:);
[~,~,endian] = computer;
if endian == 'B', x = swapbytes(x); end
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(x,'int8'));
hex = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
