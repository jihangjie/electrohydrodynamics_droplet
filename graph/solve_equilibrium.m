%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Equilibrium circular-arc initial conditions
%
% Input:
% V     : prescribed volume (default 0.25 when empty).
% c_eq  : prescribed equilibrium concentration (default 0.5 when empty
%         with surfactant; zero without surfactant).
% param : initial center from contacts, surface grid, domain bounds,
%         surface energies, and surfactant parameters.
%
% Output:
% H,C   : sampled equilibrium height and uniform concentration.
% param : updated contacts, grid spacing, and discrete volume.
% eq    : arc geometry, surface tension, and equilibrium diagnostics.
%
% This function solves the circular-arc volume and Young balance relations. 
% For both cases, prescribe volume and equilibrium concentration and solve
% for the contact angle, radius, and contact width.
% For a clean interface, the equilibrium concentration is zero.
%
% Equilibrium formulas:
% gamma = gam0 + CS*kT*log(1-c_eq/CS)
% alpha = acos((gam_SG-gam_SL)/gamma)
% R = sqrt(V/(alpha-sin(alpha)*cos(alpha)))
% x0 = (xa_initial+xb_initial)/2
% a = x0-R*sin(alpha), b = x0+R*sin(alpha)
% h(x) = sqrt(R^2-(x-x0)^2)-R*cos(alpha), a <= x <= b
% c(x) = c_eq, lambda = gamma/R
% Assume 0 < alpha < pi/2 and alpha is sufficiently far from zero.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [H,C,param,eq] = solve_equilibrium(V,c_eq,param)

    if isempty(V), V = .25; end
    if param.with_surfactant_flag == 1
        if isempty(c_eq), c_eq = .5; end
    else
        c_eq = 0;
    end
    if ~isscalar(V) || ~isreal(V) || ~isfinite(V) || V <= 0 || param.N < 3
        error('solve_equilibrium:Geometry','Require finite V>0 and N>=3.');
    end
    if ~isscalar(c_eq) || ~isreal(c_eq) || ~isfinite(c_eq) ...
            || c_eq < 0 || c_eq >= param.CS-1e-5
        error('solve_equilibrium:Concentration', ...
            'Require finite equilibrium concentration 0<=c_eq<CS-1e-5.');
    end
    center = (param.xa+param.xb)/2;
    c = c_eq;
    gamma = param.gam0+param.CS*param.kT*log1p(-c/param.CS);
    delta = param.gam_SG-param.gam_SL;
    if ~isfinite(gamma) || gamma <= 0 || delta <= 0 || delta >= gamma
        error('solve_equilibrium:Young', ...
            'Graph equilibrium requires 0 < gamma_SG-gamma_SL < gamma(c_eq).');
    end
    alpha = acos(delta/gamma);
    param.c_eq = c_eq;
    R = sqrt(V/(alpha-sin(alpha)*cos(alpha)));
    param.xa = center-R*sin(alpha);
    param.xb = center+R*sin(alpha);
    param.L = param.xb-param.xa;
    param.dx = param.L/(param.N-1);
    X = linspace(param.xa,param.xb,param.N)';
    q = X-center;

    H = ((R*sin(alpha))^2-q.^2)./(sqrt(max(R^2-q.^2,0))+R*cos(alpha));
    H([1 end]) = 0;
    C = c*ones(param.N,1);
    eq.R = R;
    eq.alpha = alpha;
    eq.c = c;
    eq.gamma = gamma;
    eq.lambda = gamma/R;
    eq.volume_exact = V;
    eq.volume_grid = trapz(X,H);
    eq.young_residual = gamma*cos(alpha)-delta;
    eq.surfactant_mass_exact = c*2*R*alpha;

    param.VOL_requested = V;
    param.VOL = eq.volume_grid;

    if param.xa <= param.X_left || param.xb >= param.X_right || max(H) >= param.Htop
        error('solve_equilibrium:Domain','Equilibrium does not fit the electrostatic domain.');
    end

end
