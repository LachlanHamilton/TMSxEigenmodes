function arrays = read_gifti(filename)
%READ_GIFTI  Minimal GIFTI reader (.surf.gii, .func.gii, .shape.gii).
%
%   arrays = read_gifti(filename)
%
% Reads every DataArray in a GIFTI file, so that no external toolbox is
% needed. Supports the encodings written by Connectome Workbench, nibabel
% and FreeSurfer (GZipBase64Binary, Base64Binary, ASCII), either byte
% order, and float32/float64/int32/uint8 data. For anything else, use the
% GIFTI toolbox (https://github.com/gllmflndn/gifti).
%
% Output: struct array, one element per DataArray, with fields
%   intent - e.g. 'NIFTI_INTENT_POINTSET', 'NIFTI_INTENT_TRIANGLE',
%            'NIFTI_INTENT_TIME_SERIES', 'NIFTI_INTENT_NONE'
%   data   - the array as double, [Dim0 x Dim1]
%
% Lachlan HW Hamilton, QIMRB 2024

txt = fileread(filename);
blocks = regexp(txt, '<DataArray(.*?)>(.*?)</DataArray>', 'tokens');
if isempty(blocks)
    error('read_gifti:empty', 'No DataArray found in %s', filename);
end

arrays = struct('intent', cell(1, numel(blocks)), 'data', []);
for k = 1:numel(blocks)
    arrays(k).intent = get_attr(blocks{k}{1}, 'Intent');
    arrays(k).data = decode_data_array(blocks{k}{1}, blocks{k}{2});
end
end

% -------------------------------------------------------------------------
function values = decode_data_array(attrs, body)
switch get_attr(attrs, 'DataType')
    case 'NIFTI_TYPE_FLOAT32'; mtype = 'single';
    case 'NIFTI_TYPE_FLOAT64'; mtype = 'double';
    case 'NIFTI_TYPE_INT32';   mtype = 'int32';
    case 'NIFTI_TYPE_UINT8';   mtype = 'uint8';
    otherwise
        error('read_gifti:dtype', 'Unsupported DataType %s.', get_attr(attrs, 'DataType'));
end

data_str = regexp(body, '<Data>(.*?)</Data>', 'tokens', 'once');
data_str = strtrim(data_str{1});
switch get_attr(attrs, 'Encoding')
    case 'ASCII'
        values = sscanf(data_str, '%f');
    case {'Base64Binary', 'GZipBase64Binary'}
        bytes = matlab.net.base64decode(data_str);
        if strcmp(get_attr(attrs, 'Encoding'), 'GZipBase64Binary')
            bytes = zlib_decompress(bytes);
        end
        values = typecast(uint8(bytes(:)), mtype);
        if strcmp(get_attr(attrs, 'Endian'), 'BigEndian')
            values = swapbytes(values);
        end
    otherwise
        error('read_gifti:encoding', 'Unsupported Encoding %s (external files are not supported).', ...
            get_attr(attrs, 'Encoding'));
end
values = double(values);

dim0 = str2double(get_attr(attrs, 'Dim0'));
dim1 = str2double(get_attr(attrs, 'Dim1'));
if isnan(dim1); dim1 = 1; end
if strcmp(get_attr(attrs, 'ArrayIndexingOrder'), 'RowMajorOrder')
    values = reshape(values, dim1, dim0).';
else
    values = reshape(values, dim0, dim1);
end
end

% -------------------------------------------------------------------------
function out = zlib_decompress(in)
% Inflate a zlib stream using the Java runtime that ships with MATLAB.
% The decompressed stream is written to a temporary file and read back,
% because MATLAB cannot pass a Java byte buffer by reference.
bin = java.io.ByteArrayInputStream(typecast(uint8(in(:)), 'int8'));
iis = java.util.zip.InflaterInputStream(bin);
tmp = [tempname '.bin'];
java.nio.file.Files.copy(iis, java.io.File(tmp).toPath(), ...
    javaArray('java.nio.file.CopyOption', 0));
iis.close();
fid = fopen(tmp, 'r');
out = fread(fid, Inf, '*uint8');
fclose(fid);
delete(tmp);
end

% -------------------------------------------------------------------------
function val = get_attr(attrs, name)
tok = regexp(attrs, [name '\s*=\s*"([^"]*)"'], 'tokens', 'once');
if isempty(tok); val = ''; else; val = tok{1}; end
end
