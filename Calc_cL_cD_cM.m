function [cL, cD, cM] = Calc_cL_cD_cM(PressureTop, PressureBot, q, c, alpha, TapLocationsTopX, TapLocationsBotX, ClarkXCoordsTop, ClarkYCoordsTop, ClarkXCoordsBot, ClarkYCoordsBot)
    % TapLocationsTopX and Y include nondimensionalized coordinates of taps from LE to TE on the
    % top. BottomTapLocations is also inclusive of the LE and TE taps.
    % Pressures just correspond to each of these coords.
    % Same convention for the ClarkX and ClarkY coords, both top and bottom
    % are inclusive of the TE and LE points
    % input alpha in degrees and everything else in SI units
    
    % might want to change this to just do trapezoid rule using the tap
    % locations......
    
    alpha = deg2rad(alpha);
    TapLocationsTopXDim = TapLocationsTopX*c;
    TapLocationsBotXDim = TapLocationsBotX*c;
    ClarkXCoordsTopDim = ClarkXCoordsTop*c;
    ClarkYCoordsTopDim = ClarkYCoordsTop*c;
    ClarkXCoordsBotDim = ClarkXCoordsBot*c;
    ClarkYCoordsBotDim = ClarkYCoordsBot*c;
   
    TapLocationsTopYDim = interp1(ClarkXCoordsTopDim, ClarkYCoordsTopDim, TapLocationsTopXDim, 'linear');
    TapLocationsBotYDim = interp1(ClarkXCoordsBotDim, ClarkYCoordsBotDim, TapLocationsBotXDim, 'linear');
    
    Np = 0;
    Ap = 0;
    Mp = 0;
    
    for i = 1:length(TapLocationsTopXDim)-1
        x1 = TapLocationsTopXDim(i);
        y1 = TapLocationsTopYDim(i);
        x2 = TapLocationsTopXDim(i+1);
        y2 = TapLocationsTopYDim(i+1);
    
        Theta = atan((y1 - y2)/(x2 - x1));
        s = norm([x2-x1,y2-y1]);
        Np = Np - (s/2) * (PressureTop(i) + PressureTop(i+1)) * cos(Theta);
        Ap = Ap - (s/2) * (PressureTop(i) + PressureTop(i+1)) * sin(Theta);
        Mp = Mp + (s/2) * (PressureTop(i) + PressureTop(i+1)) * cos(Theta)* ((x2+x1)/2 - c/4) - (s/2) * (PressureTop(i) + PressureTop(i+1)) * sin(Theta) * (y1+y2)/2; % LE
    end
    
    for i = 1:length(TapLocationsBotYDim)-1
        x1 = TapLocationsBotXDim(i);
        y1 = TapLocationsBotYDim(i);
        x2 = TapLocationsBotXDim(i+1);
        y2 = TapLocationsBotYDim(i+1);

        Theta = atan((y1 - y2)/(x2 - x1));
        s = norm([x2-x1,y2-y1]);
        Np = Np + (s/2) * (PressureBot(i) + PressureBot(i+1)) * cos(Theta);
        Ap = Ap + (s/2) * (PressureBot(i) + PressureBot(i+1)) * sin(Theta);
        Mp = Mp - (s/2) * (PressureBot(i) + PressureBot(i+1)) * cos(Theta)* ((x2+x1)/2 - c/4) + (s/2) * (PressureBot(i) + PressureBot(i+1)) * sin(Theta) * (y1+y2)/2; % LE
    end
    
    Lp = Np*cos(alpha) - Ap*sin(alpha);
    Dp = Np*sin(alpha) + Ap*cos(alpha);

    cL = Lp / (q * c);
    cD = Dp / (q * c);
    cM = Mp / (q * c^2);
