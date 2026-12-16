function intensity = focalPlaneIntensity(field)
%FOCALPLANEINTENSITY Intensity in the focal plane of a lens: |unitary 2-D FFT of the field|^2.
% The 1/sqrt(N) factor makes sum(intensity(:)) equal sum(abs(field(:)).^2) (Parseval).
% The zero spatial frequency is at index floor(N/2)+1 in both directions.
farField = fftshift(fft2(ifftshift(field)))/sqrt(numel(field));
intensity = abs(farField).^2;
end
