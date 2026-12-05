[cL, cD, cM] = Calc_cL_cD_cM(TapLocationsTopX, TapLocationsBotX, PressureTop, PressureBot, ClarkXCoordsTop, ClarkYCoordsTop, ClarkXCoordsBot, ClarkYCoordsBot, q, c);
    % TapLocationsTopX and Y include coordinates of taps from 0 to 1 on the
    % top. BottomTapLocations is also inclusive of the 0 and 1 taps.
    % Pressures just correspond to each of these coords.
    % Same convention for the ClarkX and ClarkY coords, both top and bottom
    % are inclusive of the 0 and 1 points


    PressureAtClarkTop = interp1(TapLocationsTopX, PressureTop, ClarkXCoordsTop, 'linear');
    PressureAtClarkBot = interp1(TapLocationsBotX, PressureBot, ClarkXCoordsBot, 'linear');
    
    Lp = 0;
    Dp = 0;
    Mp = 0;
    
    for i = 1:length(ClarkXCoordsTop)-1
        x1 = ClarkXCoordsTop(i);
        y1 = ClarkYCoordsTop(i);
        x2 = ClarkXCoordsTop(i+1);
        y2 = ClarkYCoordsTop(i+1);
    
        Theta = atan((y1 - y2)/(x2 - x1));
        s = norm([x2-x1,y2-y1]);
        Lp = Lp + (s/2) * (PressureAtClarkTop(i) + PressureAtClarkTop(i+1)) * cos(Theta);
        Dp = Dp + (s/2) * (PressureAtClarkTop(i) + PressureAtClarkTop(i+1)) * sin(Theta);
        Mp = Mp + (s/2) * (PressureAtClarkTop(i) + PressureAtClarkTop(i+1)) * cos(Theta)* (x2+x1)/2 + (s/2) * (PressureAtClarkTop(i) + PressureAtClarkTop(i+1)) * sin(Theta) * (y1+y2)/2; % LE
    end
    
    for i = 1:length(ClarkXCoordsBot)-1
        x1 = ClarkXCoordsBot(i);
        y1 = ClarkYCoordsBot(i);
        x2 = ClarkXCoordsBot(i+1);
        y2 = ClarkYCoordsBot(i+1);

        Theta = atan((y1 - y2)/(x2 - x1));
        s = norm([x2-x1,y2-y1]);
        Lp = Lp + (s/2) * (PressureAtClarkBot(i) + PressureAtClarkBot(i+1)) * cos(Theta);
        Dp = Dp + (s/2) * (PressureAtClarkBot(i) + PressureAtClarkBot(i+1)) * sin(Theta);
        Mp = Mp + (s/2) * (PressureAtClarkBot(i) + PressureAtClarkBot(i+1)) * cos(Theta)* (x2+x1)/2 + (s/2) * (PressureAtClarkBot(i) + PressureAtClarkBot(i+1)) * sin(Theta) * (y1+y2)/2; % LE
    end
    
    cL = Lp / (q * c);
    cD = Dp / (q * c);
    cM = Mp / (q * c^2);

