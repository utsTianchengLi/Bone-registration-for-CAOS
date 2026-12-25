function f = griddedInterpolant (X, Y, Z, V, method)
% Replication shim (not by the authors): GNU Octave has no griddedInterpolant.
% Covers what this repository uses: a 3-D ndgrid with regular spacing, methods
% 'linear' (default) and 'nearest', and linear/nearest extrapolation outside
% the grid like MATLAB. Returns a function handle, called as f(x, y, z).
if nargin < 5
  method = 'linear';
end
o = [X(1,1,1), Y(1,1,1), Z(1,1,1)];
h = [X(2,1,1), Y(1,2,1), Z(1,1,2)] - o;
s = size (V);
axes_ok = [max(abs (X(:,1,1)' - (o(1) + h(1)*(0:s(1)-1)))), ...
           max(abs (Y(1,:,1)  - (o(2) + h(2)*(0:s(2)-1)))), ...
           max(abs (squeeze (Z(1,1,:))' - (o(3) + h(3)*(0:s(3)-1))))];
if any (axes_ok > 1e-6)
  error ('griddedInterpolant shim: regular ndgrid expected');
end
switch method
  case 'linear'
    f = @(x, y, z) gi_linear (o, h, s, V, x, y, z);
  case 'nearest'
    f = @(x, y, z) gi_nearest (o, h, s, V, x, y, z);
  otherwise
    error ('griddedInterpolant shim: method %s not covered', method);
end
end

function v = gi_linear (o, h, s, V, x, y, z)
a = (x - o(1))/h(1);  b = (y - o(2))/h(2);  c = (z - o(3))/h(3);
i = min (max (floor (a), 0), s(1)-2);
j = min (max (floor (b), 0), s(2)-2);
k = min (max (floor (c), 0), s(3)-2);
a = a - i;  b = b - j;  c = c - k;
n = 1 + i + s(1)*(j + s(2)*k);
p = s(1);  q = s(1)*s(2);
% V is 3-D, so V(n) has the shape of n, which is the shape of the query
v = (1-c).*((1-b).*((1-a).*V(n)   + a.*V(n+1))   + b.*((1-a).*V(n+p)   + a.*V(n+p+1))) ...
     + c .*((1-b).*((1-a).*V(n+q) + a.*V(n+q+1)) + b.*((1-a).*V(n+p+q) + a.*V(n+p+q+1)));
end

function v = gi_nearest (o, h, s, V, x, y, z)
i = min (max (round ((x - o(1))/h(1)), 0), s(1)-1);
j = min (max (round ((y - o(2))/h(2)), 0), s(2)-1);
k = min (max (round ((z - o(3))/h(3)), 0), s(3)-1);
v = V(1 + i + s(1)*(j + s(2)*k));
end
