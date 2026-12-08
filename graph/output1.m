%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Write scalar diagnostics
%
% Input:
% H,C   : height and concentration.
% param : grid, time, surface energies, and open output handle.
%
% Output:
% param    : unchanged parameter structure.
% out1.dat : appended time, surface mass, volume, contact positions,
%            endpoint concentrations, tensions, and contact-angle cosines.
%
% Functionality:
% Calculate and write the eleven scalar diagnostics for one snapshot.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function param = output1(H, C, param)

    fid_out1 = param.fid_out1;
    tt = param.tt;
    dx = param.dx;
    N = param.N;

    % check conservation of c*g
    int_gc = calculate_integral_gc(H, C, param);

    % check conservation of h
    int_h = calculate_integral_h(H, param);
%     fprintf("#plot = %d OUTPUT: tt = %g int_gc =%g int_h=%g xa=%g xb=%g x_Left=%g x_right=%g\n", ...
%         param.i_plot, tt, int_gc, int_h, param.xa, param.xb, param.X_left, param.X_right);

    cos_angle_left = 1.0/sqrt(1+((-1.5*H(1)+2.0*H(2)-0.5*H(3))/(dx))^2);
    cos_angle_right = 1.0/sqrt(1+((0.5*H(N-2)-2*H(N-1)+1.5*H(N))/(dx))^2);

    fprintf(fid_out1,"%g %g %g %g %g %g %g %g %g %g %g\n", ...
        tt, int_gc, int_h, param.xa, param.xb,...
        C(1),C(end),gam_fun(C(1),param),gam_fun(C(end),param),...
        cos_angle_left, cos_angle_right);

end

function int_gc = calculate_integral_gc(H, C, param)
    N = param.N;
    dx = param.dx;
    g = zeros(N,1);

    for i = 2:N-1
        g(i) = sqrt(1+((H(i+1)-H(i-1))/(2.0*dx))^2);
    end
    g(1) = sqrt(1+((-1.5*H(1)+2.0*H(2)-0.5*H(3))/(dx))^2);
    g(N) = sqrt(1+((0.5*H(N-2)-2*H(N-1)+1.5*H(N))/(dx))^2);

    int_gc = trapz(g.*C)*dx;

end

function int_h = calculate_integral_h(H, param)
    N = param.N;
    dx = param.dx;

    int_h = sum(H(2:N-1));

    int_h = int_h + 0.5*H(1)+0.5*H(N);

    int_h = int_h * dx;

end

function gam_cc = gam_fun(cc,param)
    gam0 = param.gam0;
    CS = param.CS;
    kT = param.kT;

    if(cc > CS-1e-5)
        disp("error, cc > CS");
    end

    gam_cc = gam0+CS*kT*log(1-cc/CS);

%     gam_cc = 2+ log(1-cc); % used in Gao-Liu 2019

end
