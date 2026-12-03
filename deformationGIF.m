function deformationGIF(fileName, h, Psi, phase_dif, Y, Z, ~, ~, ~, lapse, polarization)
    % Preserve original arguments; existing callers default to plus.
    if nargin < 11
        polarization = '+';
    end
    X = Y - (min(Y(:)) + max(Y(:))) / 2;
    transverseY = Z - (min(Z(:)) + max(Z(:))) / 2;
    radius = hypot(X, transverseY);
    pattern = polarizationPattern(X, transverseY, polarization);
    for k = 1:length(phase_dif)
        phase = phase_dif(length(phase_dif) - k + 1);
        Psi = sin(radius + phase) .* pattern;
        clf(h);
        mesh(X, transverseY, Psi);
        colormap([1 1 1]);
        ax = gca;
        set(ax, 'Color', [0 0 0], 'Clipping', 'off');
        axis equal;
        axis([min(X(:)), max(X(:)), min(transverseY(:)), max(transverseY(:)), -1, 1]);
        title(['Schematic wave pattern: ' polarization ' polarization'], ...
              'FontSize', 16, 'Color', [1 1 1]);
        view([60, 30]);
        drawnow;
        [D, cm] = rgb2ind(frame2im(getframe(h)), 256);
        if k == 1
            imwrite(D, cm, fileName, 'gif', 'loopcount', Inf, 'delaytime', lapse);
        else
            imwrite(D, cm, fileName, 'gif', 'writemode', 'append', 'delaytime', lapse);
        end
    end
end
