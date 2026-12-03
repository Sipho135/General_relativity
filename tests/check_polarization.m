function check_polarization()
    % Run from the repository root: addpath('tests'); check_polarization
    assert(polarizationPattern(1, 0, '+') == 1);
    assert(polarizationPattern(0, 1, '+') == -1);
    assert(polarizationPattern(1, 1, '+') == 0);
    assert(polarizationPattern(1, 1, 'x') == 1);
    assert(polarizationPattern(1, -1, 'x') == -1);
    assert(polarizationPattern(1, 0, 'x') == 0);
    [X, Y] = meshgrid(-2:2, -2:2);
    for mode = {'+', 'x'}
        values = polarizationPattern(X, Y, mode{1});
        assert(all(isfinite(values(:))));
        assert(values(3, 3) == 0);
    end
    rotatedPlus = polarizationPattern((X+Y)/sqrt(2), (-X+Y)/sqrt(2), '+');
    cross = polarizationPattern(X, Y, 'x');
    assert(max(abs(rotatedPlus(:) - cross(:))) < 1e-12);
    rejected = false;
    try
        polarizationPattern(1, 0, 'invalid');
    catch
        rejected = true;
    end
    assert(rejected);
    disp('Polarization pattern checks passed.');
end
