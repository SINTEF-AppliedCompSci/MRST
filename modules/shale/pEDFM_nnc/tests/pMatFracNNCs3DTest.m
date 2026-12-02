function tests = pMatFracNNCs3DTest
%Unit tests for pMatFracNNCs3D (shale module, pEDFM projection connections)
%
% SYNOPSIS:
%   results = runtests('pMatFracNNCs3DTest');
%
% DESCRIPTION:
%   Builds diagonal fracture plates in a small Cartesian box with the shale
%   module's EDFM chain and checks the projection connections that
%   pMatFracNNCs3D adds:
%     - G.nnc.T stays row-aligned with G.nnc.cells;
%     - each projected row's transmissibility follows from its own cells and
%       area, T = harmonic(k_1, k_2) * area / distance;
%     - a face whose normal is not exactly axis-aligned is handled.

%{
Copyright 2009-2026 SINTEF Digital, Mathematics & Cybernetics.

This file is part of The MATLAB Reservoir Simulation Toolbox (MRST).

MRST is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

MRST is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with MRST.  If not, see <http://www.gnu.org/licenses/>.
%}

    tests = functiontests(localfunctions);
end

function setupOnce(t)
    mrstModule add hfm shale
    t.TestData.tol = 1e-3;
    % Two vertical plates at 45 degrees to the grid. Neighbouring host cells
    % then project onto the same matrix pair, which pMatFracNNCs3D merges.
    t.TestData.plates = {[20 15 5; 20 15 45; 75 70 45; 75 70 5], ...
                         [35 25 5; 35 25 45; 85 75 45; 85 75 5]};
end

function testTransAlignedWithCells(t)
    for n = 1:2
        G = projectedGrid(t.TestData.plates(1:n), t.TestData.tol, false);
        verifyEqual(t, numel(G.nnc.T), size(G.nnc.cells, 1), ...
            sprintf('%d plate(s): G.nnc.T must have one entry per G.nnc.cells row', n));
    end
end

function testProjectedTransFromOwnCellsAndArea(t)
    [G, n0] = projectedGrid(t.TestData.plates, t.TestData.tol, false);
    r = (n0 + 1:size(G.nnc.cells, 1))';
    verifyGreaterThan(t, numel(r), 0);
    verifyEqual(t, numel(G.nnc.T), size(G.nnc.cells, 1));
    verifyEqual(t, G.nnc.T(r), expectedProjectedT(G, r), 'RelTol', 1e-10);
end

function testNonAxisAlignedFace(t)
    % On grids that are not Cartesian, face normals are not axis-aligned. Tilt
    % every face normal slightly; the projection must still choose the
    % dominant direction and give the same connections.
    tol = t.TestData.tol;
    [G0, n0] = projectedGrid(t.TestData.plates(1), tol, false);
    [G1, n1] = projectedGrid(t.TestData.plates(1), tol, true);
    verifyEqual(t, n1, n0);
    verifyEqual(t, G1.nnc.cells, G0.nnc.cells);
    verifyEqual(t, G1.nnc.pDir, G0.nnc.pDir);
    % Projections of the vertical plate onto horizontal faces have zero area
    % (T = 0) on the Cartesian grid; the tilt makes them of the order of the
    % tilt times the largest T, hence the absolute tolerance.
    verifyEqual(t, G1.nnc.T, G0.nnc.T, 'RelTol', 1e-6, 'AbsTol', 1e-6 * max(G0.nnc.T));
end

function [G, n0] = projectedGrid(plates, tol, tiltNormals) %#ok<INUSD> tol is used inside evalc
    G = cartGrid([10 10 5], [100 100 50]);
    G = computeGeometry(G);
    G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
    fp = struct('points', {}, 'aperture', {}, 'poro', {}, 'perm', {});
    for k = 1:numel(plates)
        fp(k).points   = plates{k};
        fp(k).aperture = 0.04;
        fp(k).poro     = 0.5;
        fp(k).perm     = 1000*darcy;
    end
    evalc(['[G, fp] = EDFMshalegrid(G, fp, ''Tolerance'', tol, ''plotgrid'', false, ', ...
           '''fracturelist'', 1:numel(fp));', ...
           'G = fracturematrixShaleNNC3D(G, tol);', ...
           '[G, fp] = fracturefractureShaleNNCs3D(G, fp, tol);']);
    if tiltNormals
        N = G.faces.normals;
        G.faces.normals = N + 1e-6 * vecnorm(N, 2, 2) .* [0.3, -0.2, 0.1];
    end
    n0 = size(G.nnc.cells, 1);
    evalc('G = pMatFracNNCs3D(G, tol);');
end

function T = expectedProjectedT(G, r)
    k  = G.rock.perm(:, 1);
    c1 = G.nnc.cells(r, 1);
    c2 = G.nnc.cells(r, 2);
    d  = vecnorm(G.cells.centroids(c1, :) - G.cells.centroids(c2, :), 2, 2);
    T  = 2 ./ (1 ./ k(c1) + 1 ./ k(c2)) .* G.nnc.area(r) ./ d;
end
