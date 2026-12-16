function [amplitude, secondHalf] = twoRegionBeam(gridSize, pitch, waist)
%TWOREGIONBEAM Gaussian field amplitude on the SLM grid and the mask of the controlled half.
% gridSize = [rows columns], pitch in m, waist = 1/e radius of the amplitude in m.
% The SLM field for a phase step theta is amplitude.*exp(1i*theta*secondHalf).
iy = -floor(gridSize(1)/2):ceil(gridSize(1)/2)-1;
ix = -floor(gridSize(2)/2):ceil(gridSize(2)/2)-1;
[xx,yy] = meshgrid(ix*pitch,iy*pitch);
amplitude = exp(-(xx.^2+yy.^2)/waist^2);
secondHalf = xx >= 0;
end
