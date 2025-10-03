clear
close all
clc

%% Add paths
addpath('coordinate_transforms_functions/');

%% Data Location
fileLocation = 'Novatel_Rover.mat'; fileLocationEph = 'Novatel_Base1.mat';

ephData = load(fileLocationEph);
rcvr.ephemerides = ephData.r1.ephemerides;
ephemerides = rcvr.ephemerides;
range_data = load(fileLocation);

%% constants
c = 299792458;
freq(1)=1575.42*10^6;		%L1 carrier frequency (Hz)
freq(2)=1227.6*10^6;		%L2 carrier frequency (Hz)
freq(3)=347.82*10^6;		%Widelaned carrier frequency (Hz)
freq(4)=2803.02*10^6;		%Narrowlaned carrier frequency (Hz)
wavelength=c./freq;			%Carrier wavelength (m) (1:L1, 2:L2, 3:WL)
omega_ie = 7.2921151467e-5;

rcvr.eof = 1;
getNextMeas = 1;

% initial data structure for one measurement time
rcvr.psrL1 = NaN(33,1);
oldrcvr = rcvr;

index = 1;

%% Main
while ~rcvr.eof
    
    while getNextMeas

        %% parse data here -- load data from one measurement time step from range_data. Use the same variable names to make it easy.
        % you should define a rcvr struct with the following variables
        % rcvr.psrL1 33x1 array of pseudoranges with element 33 = gpsTime
        % rcvr.dopL1 33x1 array of doppler measurements with element 33 = gpsTime
        % rcvr.usrpos 3x1 array of positions in ECEF coordinates
        % rcvr.usrvel 3x1 array of velocity in ECEF coordinates
        
        oldrcvr = rcvr;
        
        rcvr.psrL1 = range_data.r1.psrL1(:,index);
        
        % load data for nex step
        
        % check if eof
        rcvr.eof = 1;
        
        getNextMeas  = 0;

    end

    getNextMeas = 1;
    
    if index>1
        
    % check if data avialable
    
    % record data that may be helpful for debugging
    
    % check number of measurements (if four or more update nav solution)
    
    % calculate satellite positions 
    [svpos,svvel,svclk,svprns] = get_sv_position2(ephemerides,rcvr.psrL1);
    [oldsvpos, ...= get_sv_position2(ephemerides,oldrcvr.psrL1);
        
    % unused for standard positioning [oldsvpos,oldsvvel,oldsvclk,oldsvprns] = get_sv_position2(ephemerides,oldrcvr.psrL1);
    
    % generate geometry matrix
    
    % generate residual vector
    
    % estimate position and clock bias (and velocity later)
    
    % record estimates
    
    % compare estimates to Novatel calculated positions
    
    end
    index = index+1;
    
end


%% example -- plot ECEF position solution with satellite imagery

% convert to latitude, longitude, altitude coordinates
[lat, lon, alt] = wgsxyz2lla(range_data.r1.usrpos(:,1));
figure
plot(lon,lat,'.','MarkerSize',10)
axis([lon-0.025 lon+0.025 lat-0.025 lat+0.025])

% you can download plot_google_map for the internet. To use this you need a google maps API Key. Google it.
plot_google_map('MapType','satellite');

