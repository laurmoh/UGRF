function [X]=skew(x)
%Returns a skew symmetric matrix of the entries in vector x.  If the input
%vector x=[x;y;z], the output matrix X will be:
%		[ 0	-z  y]
% X =	[ z	 0 -x]
%		[-y  x  0]

X=[0 -x(3) x(2); x(3) 0 -x(1); -x(2) x(1) 0];