function pattern = polarizationPattern(X, Y, polarization)
    % Schematic cos(2 theta) / sin(2 theta) pattern, not a spacetime metric.
    radiusSquared = X.^2 + Y.^2;
    denominator = radiusSquared;
    denominator(radiusSquared == 0) = 1;
    if strcmp(polarization, '+')
        pattern = (X.^2 - Y.^2) ./ denominator;
    elseif strcmp(polarization, 'x')
        pattern = 2 .* X .* Y ./ denominator;
    else
        error('Polarization must be ''+'' or ''x''.');
    end
    pattern(radiusSquared == 0) = 0;
end
