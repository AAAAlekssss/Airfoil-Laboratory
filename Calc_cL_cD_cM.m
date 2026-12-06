function [cL, cD, cM] = Calc_cL_cD_cM(PressureTop, PressureBot, q, c, alpha, TapLocationsTopX, TapLocationsBotX, ClarkXCoordsTop, ClarkYCoordsTop, ClarkXCoordsBot, ClarkYCoordsBot);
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
   
    PressureAtClarkTop = interp1(TapLocationsTopXDim, PressureTop, ClarkXCoordsTopDim, 'linear');
    PressureAtClarkBot = interp1(TapLocationsBotXDim, PressureBot, ClarkXCoordsBotDim, 'linear');
    
    Np = 0;
    Ap = 0;
    Mp = 0;
    
    for i = 1:length(ClarkXCoordsTop)-1
        x1 = ClarkXCoordsTopDim(i);
        y1 = ClarkYCoordsTopDim(i);
        x2 = ClarkXCoordsTopDim(i+1);
        y2 = ClarkYCoordsTopDim(i+1);
    
        Theta = atan((y1 - y2)/(x2 - x1));
        s = norm([x2-x1,y2-y1]);
        Np = Np + (s/2) * (PressureAtClarkTopDim(i) + PressureAtClarkTopDim(i+1)) * cos(Theta);
        Ap = Ap + (s/2) * (PressureAtClarkTopDim(i) + PressureAtClarkTopDim(i+1)) * sin(Theta);
        Mp = Mp + (s/2) * (PressureAtClarkTopDim(i) + PressureAtClarkTopDim(i+1)) * cos(Theta)* (x2+x1)/2 + (s/2) * (PressureAtClarkTopDim(i) + PressureAtClarkTopDim(i+1)) * sin(Theta) * (y1+y2)/2; % LE
    end
    
    for i = 1:length(ClarkXCoordsBot)-1
        x1 = ClarkXCoordsBotDim(i);
        y1 = ClarkYCoordsBotDim(i);
        x2 = ClarkXCoordsBotDim(i+1);
        y2 = ClarkYCoordsBotDim(i+1);

        Theta = atan((y1 - y2)/(x2 - x1));
        s = norm([x2-x1,y2-y1]);
        Np = Np + (s/2) * (PressureAtClarkBotDim(i) + PressureAtClarkBotDim(i+1)) * cos(Theta);
        Ap = Ap + (s/2) * (PressureAtClarkBotDim(i) + PressureAtClarkBotDim(i+1)) * sin(Theta);
        Mp = Mp + (s/2) * (PressureAtClarkBotDim(i) + PressureAtClarkBotDim(i+1)) * cos(Theta)* (x2+x1)/2 + (s/2) * (PressureAtClarkBotDim(i) + PressureAtClarkBotDim(i+1)) * sin(Theta) * (y1+y2)/2; % LE
    end
    
    Lp = Np*cos(alpha) - Ap*sin(alpha);
    Dp = Np*sin(alpha) - Ap*cos(alpha);

    cL = Lp / (q * c);
    cD = Dp / (q * c);
    cM = Mp / (q * c^2);

