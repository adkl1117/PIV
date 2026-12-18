function xc = zero_cross(x, s, which)
% Position where s changes from negative to non-negative (linear interpolation).
% which = 'first' or 'last' crossing. NaN if there is none.
x = x(:); s = s(:); j = find(s(1:end-1)<0 & s(2:end)>=0, 1, which);
if isempty(j), xc = NaN; else, xc = x(j) - s(j)*(x(j+1)-x(j))/(s(j+1)-s(j)); end
end
