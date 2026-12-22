function id = cuh2_error_id(nout, varargin)
% Identifier of the error cuh2_mex raises when it is called with these
% arguments and nout outputs, '' when it raises none.
id = '';
out = cell(1, nout);
try
  [out{:}] = cuh2_mex(varargin{:});
catch err
  id = err.identifier;
end
end
