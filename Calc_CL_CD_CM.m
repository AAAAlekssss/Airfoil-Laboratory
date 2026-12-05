[cL, cD, cM] = Calc_CL_CD_CM(TapLocationsTopX, TapLocationsBotX, PressureTop, PressureBot, ClarkXCoordsTop, ClarkYCoordsTop, ClarkXCoordsBot, ClarkYCoordsBot);
    
    PressureAtClarkTop = interp1(TapLocationsTopX, PressureTop, ClarkXCoordsTop, 'linear');
    PressureAtClarkBot = interp1(TapLocationsBotX, PressureBot, ClarkXCoordsBot, 'linear');
    
    Lp = 0;
    Dp = 0;
    Mp = 0;
    
    for i = 1:length(ClarkXCoordsTop)
        x1 = ClarkXCoordsTop(i);
        y1 = ClarkYCoordsTop(i);
        x2 = ClarkXCoordsTop(i+1);
        y2 = ClarkYCoordsTop(i+1);
    
        Theta = arctan((y1 - y2)/(x2 - x1));
        s = norm(x2-x1,y2-y1);
        Lp = L + (s/2) * (PressureAtClarkTop(i) + PressureAtClarkTop(i+1)) * cos(Theta);
        Dp = D + (s/2) * (PressureAtClarkTop(i) + PressureAtClarkTop(i+1)) * sin(Theta);
        Mp = M + (s/2) * (PressureAtClarkTop(i) + PressureAtClarkTop(i+1)) * cos(Theta)* (x2+x1)/2 + (s/2) * (PressureAtClarkTop(i) + PressureAtClarkTop(i+1)) * sin(Theta) * (y1+y2)/2; % LE
    end

    
    for i = 1:length(ClarkXCoordsBot)
        x1 = ClarkXCoordsBot(i);
        y1 = ClarkYCoordsBot(i);
        x2 = ClarkXCoordsBot(i+1);
        y2 = ClarkYCoordsBot(i+1);

        Theta = arctan((y1 - y2)/(x2 - x1));
        s = norm(x2-x1,y2-y1);
        Lp = L + (s/2) * (PressureAtClarkBot(i) + PressureAtClarkBot(i+1)) * cos(Theta);
        Dp = D + (s/2) * (PressureAtClarkBot(i) + PressureAtClarkBot(i+1)) * sin(Theta);
        Mp = M + (s/2) * (PressureAtClarkBot(i) + PressureAtClarkBot(i+1)) * cos(Theta)* (x2+x1)/2 + (s/2) * (PressureAtClarkBot(i) + PressureAtClarkBot(i+1)) * sin(Theta) * (y1+y2)/2; % LE
    end
    
    cL = Lp / (q * c);
    cD = Dp / (q * c);
    cM = Mp / (q * c^2);
    
