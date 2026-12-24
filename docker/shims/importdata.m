function out = importdata (fname)
% Replication shim (not by the authors): MATLAB's importdata returns in .data
% the block of numeric columns to the right of the text columns. In the NDI
% tracker files these are Rz,Ry,Rx,Tx,Ty,Tz,Error,Markers (after State), so
% that the authors' .data(:,4:6) is Tx,Ty,Tz.
lines = strsplit (strtrim (strrep (fileread (fname), sprintf ('\r'), '')), sprintf ('\n'));
out.colheaders = strsplit (lines{1}, ',');
nc = numel (out.colheaders);
cells = cell (numel (lines) - 1, nc);
for i = 2:numel (lines)
  cells(i-1,:) = strsplit (lines{i}, ',', 'CollapseDelimiters', false);
end
num = str2double (cells);
last_text = find (any (isnan (num), 1), 1, 'last');
out.data = num(:, last_text+1:end);
out.colheaders = out.colheaders(last_text+1:end);
end
