function [names, vals] = flatten_output(x, prefix)
% FLATTEN_OUTPUT  Nested Kalman output (structs of Series) to lists of names and double arrays.
%
%   [names, vals] = flatten_output(out, "")
%
% Each Series becomes [start; data(:)]; MSE Series (cell data, one matrix per period) are
% stacked. Names join the struct path with underscores, e.g. "Smooth_Mean_x1".
names = strings(0, 1);  vals = cell(0, 1);
for f = reshape(string(fieldnames(x)), 1, [])
    v = x.(f);
    key = f;
    if prefix ~= "", key = prefix + "_" + f; end
    if isstruct(v)
        [n, w] = flatten_output(v, key);
        names = [names; n];  vals = [vals; w]; %#ok<AGROW>
    elseif isa(v, "Series")
        data = v.Data;
        if iscell(data), data = cellfun(@(c) c(:), data(:), UniformOutput=false); data = vertcat(data{:}); end
        names(end+1, 1) = key;  vals{end+1, 1} = [double(v.StartAsNumeric); double(data(:))]; %#ok<AGROW>
    elseif isnumeric(v)
        names(end+1, 1) = key;  vals{end+1, 1} = double(v(:)); %#ok<AGROW>
    end
end
end
