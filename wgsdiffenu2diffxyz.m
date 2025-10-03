% Function enu = wgsenu2xyz(xyz, reflat, reflon, refalt) returns
% a 3 x 1 vector enu which represents the x, y, and z
% coordinates (in meters in ECEF frame) of a point with east, north and up coordinates
% located at latitude reflat (degrees), longitude reflon (degrees)
% and altitude above the WGS84 ellipsoid refalt (meters)
%
% Note: Requires functions wgslla2xyz.m and rot.m to be in the 
% same directory

function xyz = wgsdiffenu2diffxyz(diffenu, reflat, reflon)

[m n] = size(diffenu);
if m ~= 3 || n ~= 1
	error('wgsxyz2enu: xyz input vector must be 3 x 1');
end

[m n] = size(reflat);
if m ~= 1 || n ~= 1
	error('wgsxyz2enu: reflat input vector must be scalar');
end

[m n] = size(reflon);
if m ~= 1 || n ~= 1
	error('wgsxyz2enu: reflon input vector must be scalar');
end

% Now rotate the (often short) diffxyz vector to enu frame

R1=rot(90+reflon, 3);
R2=rot(90-reflat, 1);
R=R2*R1;

xyz=R'*diffenu;

return;

           