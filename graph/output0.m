%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Write surface fields
%
% Input:
% H,C,Phi   : height, concentration, and interface potential.
% Vtau,Vn   : tangential and normal velocities.
% param     : grid, time, open output handle, and output counter.
%
% Output:
% param   : parameter structure with the output counter incremented.
% out.dat : appended columns x, H, C, Phi, Vtau, Vn, time.
%
% Functionality:
% Write one surface snapshot and print its volume, surfactant mass,
% and contact positions.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function param = output0(H, C, Phi, Vtau, Vn, param)

    fid_out = param.fid_out;
    tt = param.tt;
    dx = param.dx;
    N = param.N;

    for i = 1:N
        xx = param.xa+(i-1) * dx; 
        
        fprintf(fid_out, '%g %g %g %g %g %g %g\n', ...
            xx, H(i), C(i), Phi(i), Vtau(i), Vn(i), tt);
    end

    fprintf(fid_out, '\n\n');

    % check conservation of c*g
    int_gc = calculate_integral_gc(H, C, param);

    % check conservation of h
    int_h = calculate_integral_h(H, param);
    fprintf("#plot = %d OUTPUT: tt = %g int_gc =%g int_h=%g xa=%g xb=%g x_Left=%g x_right=%g\n", ...
        param.i_plot, tt, int_gc, int_h, param.xa, param.xb, param.X_left, param.X_right);

    param.i_plot = param.i_plot + 1;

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
