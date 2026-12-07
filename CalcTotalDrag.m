function [D, cD, u] = CalcTotalDrag(RakePressures, RakePositionsy, rho, Uinf, q, PstaticPitot, c)
    % input vector of rake positions in ascending or descending order and
    % corresponding total pressures (what should be measured by rake) and
    % this should calculate Drag and cD for the trial

    % Finding deltap and u from using Pstatic from pitot tube and total pressure from
    % the rake

    deltap = RakePressures - PstaticPitot;
    deltap(deltap < 0) = 0;
    u = sqrt((2 .* deltap) ./ rho); % speed at each tap

    % Essentially just going to do trapezoid rule here:
    D = 0;

    for i = 1:length(RakePressures)-1
        dy = norm(RakePositionsy(i)-RakePositionsy(i+1));
        u1 = u(i);
        u2 = u(i + 1);
        D = D + 1/2*rho*dy*(u1*(Uinf-u1) + u2*(Uinf-u2));
    end

    cD = D/(1/2*rho*Uinf^2*c);
