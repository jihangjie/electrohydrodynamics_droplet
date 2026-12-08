function phi = smooth_bottom_potential(x,delta,ubottom)
% Smooth substrate voltage from 0 to ubottom; delta has the same units as x.
    validateattributes(delta,{'numeric'},{'real','scalar','finite','positive'});
    validateattributes(ubottom,{'numeric'},{'real','scalar','finite'});
    phi = 0.5*ubottom*(1+tanh(x./delta));
end
