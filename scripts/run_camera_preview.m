function result = run_camera_preview(cfg)
%RUN_CAMERA_PREVIEW Predicted camera intensity for the adjacent-region model.
% Centered zero padding samples the SAME finite SLM aperture more finely in
% the Fourier plane. This is not a camera-pixel or hardware-resolution model.
% All frames use one fixed linear intensity scale (no frame auto-exposure).
if nargin<1, cfg=setupProject(); end
optics=cfg.optics;
optics.gratingCycles=[0 0];
optics.visibility=1; optics.background=0;
[mask,common,amplitude]=generateTwoRegionMask(optics);
padding=8; paddedSize=padding*optics.gridSize;
rows=floor(paddedSize(1)/2)-floor(optics.gridSize(1)/2)+(1:optics.gridSize(1));
cols=floor(paddedSize(2)/2)-floor(optics.gridSize(2)/2)+(1:optics.gridSize(2));
left=zeros(paddedSize); right=left;
field=amplitude.*exp(1i*common);
left(rows,cols)=field.*(~mask); right(rows,cols)=field.*mask;
FL=fftshift(fft2(ifftshift(left)))/sqrt(prod(paddedSize));
FR=fftshift(fft2(ifftshift(right)))/sqrt(prod(paddedSize));
inputPower=sum(abs(field(:)).^2);
powerError=abs(sum(abs(FL(:)+FR(:)).^2)-inputPower)/inputPower;
assert(powerError<1e-12,'Padded FFT failed power conservation.');
xFocal=(-floor(paddedSize(2)/2):ceil(paddedSize(2)/2)-1)* ...
    optics.wavelength*optics.focalLength/(paddedSize(2)*optics.pixelPitch(2));
yFocal=(-floor(paddedSize(1)/2):ceil(paddedSize(1)/2)-1)* ...
    optics.wavelength*optics.focalLength/(paddedSize(1)*optics.pixelPitch(1));
originalDx=optics.wavelength*optics.focalLength/(optics.gridSize(2)*optics.pixelPitch(2));
originalDy=optics.wavelength*optics.focalLength/(optics.gridSize(1)*optics.pixelPitch(1));
roiHalf=[1.5*originalDx 1.5*originalDy];
% Resolve the central diffraction feature without plotting empty field area.
xKeep=abs(xFocal)<.32e-3; yKeep=abs(yFocal)<.24e-3;
FL=FL(yKeep,xKeep); FR=FR(yKeep,xKeep);
xFocal=xFocal(xKeep); yFocal=yFocal(yKeep);
[xx,yy]=meshgrid(xFocal,yFocal);
roiMask=abs(xx)<roiHalf(1) & abs(yy)<roiHalf(2);
zeroPhase=abs(FL+FR).^2; commonPeak=max(zeroPhase(:));
phases=[0 pi/2 pi 3*pi/2];
phaseLabels={'0: central bright spot','pi/2: asymmetric','pi: split lobes','3pi/2: opposite asymmetry'};
frames=zeros([size(FL) numel(phases)]);
fig=figure('Visible','off','Color','w','Position',[70 100 1400 390]);
tiledlayout(1,4,'TileSpacing','compact','Padding','compact');
for k=1:numel(phases)
    frames(:,:,k)=abs(FL+exp(1i*phases(k))*FR).^2;
    nexttile; imagesc(1e3*xFocal,1e3*yFocal,frames(:,:,k)/commonPeak);
    axis image xy; clim([0 1]); colormap(gray(256)); hold on;
    rectangle('Position',1e3*[-roiHalf 2*roiHalf], ...
        'EdgeColor',[.95 .55 .08],'LineWidth',1);
    xlabel('Fourier x (mm)'); if k==1, ylabel('Fourier y (mm)'); end
    title(phaseLabels{k},'Interpreter','none');
end
cb=colorbar; cb.Layout.Tile='east'; cb.Label.String='Intensity / common peak';
sgtitle('Simulated camera appearance: fixed grayscale; orange rectangle marks the ROI');
saveProjectFigure(fig,cfg.resultsDir,'camera_expected_phase_scan'); close(fig);

% Calibrate on the finer focal-plane samples; original study data are intact.
scan=linspace(0,2*pi,49).'; signals=zeros(size(scan));
for k=1:numel(scan)
    frame=abs(FL+exp(1i*scan(k))*FR).^2;
    signals(k)=sum(frame(roiMask));
end
calibration=calibrateInterference(scan,signals);
assert(calibration.passed,'Preview calibration failed.');
gains=[.5 1.4 1.9 2]; names={'Fixed point','Period two','Period four','Chaos'};
nFrames=6; phaseSequence=zeros(4,nFrames); contrast=phaseSequence;
measuredContrast=phaseSequence;
movieFrames=zeros([size(FL) nFrames numel(gains)]);
fig=figure('Visible','off','Color','w','Position',[70 70 1230 830]);
tiledlayout(numel(gains),nFrames,'TileSpacing','compact','Padding','compact');
for j=1:numel(gains)
    q=acos(.123);
    for n=1:3000, q=mod(gains(j)*cos(q),2*pi); end
    for k=1:nFrames
        theta=mod(q-calibration.delta,2*pi);
        frame=abs(FL+exp(1i*theta)*FR).^2;
        phaseSequence(j,k)=theta; contrast(j,k)=cos(q);
        measuredContrast(j,k)=(sum(frame(roiMask))-calibration.A)/calibration.B;
        movieFrames(:,:,k,j)=frame;
        nexttile; imagesc(1e3*xFocal,1e3*yFocal,frame/commonPeak);
        axis image xy; clim([0 1]); colormap(gray(256)); xticks([]); yticks([]);
        xlabel(sprintf('x = %+.3f',contrast(j,k)));
        if k==1, ylabel({names{j},sprintf('g = %.1f',gains(j))}); end
        if j==1, title(sprintf('Frame %d',k)); end
        q=mod(gains(j)*cos(q),2*pi);
    end
end
sgtitle('Predicted consecutive camera frames after settling: one exposure per feedback update');
saveProjectFigure(fig,cfg.resultsDir,'camera_expected_feedback_frames'); close(fig);
mapError=max(abs(contrast(:)-measuredContrast(:)));
assert(mapError<1e-12,'Camera sequence failed phase-offset normalization.');
result=struct('optics',optics,'padding',padding,'xFocal',xFocal,'yFocal',yFocal, ...
    'phases',phases,'frames',frames,'commonPeak',commonPeak,'roiMask',roiMask, ...
    'calibration',calibration,'gains',gains,'phaseSequence',phaseSequence, ...
    'contrast',contrast,'movieFrames',movieFrames,'powerRelativeError',powerError, ...
    'normalizedSignalMaxError',mapError);
save(fullfile(cfg.resultsDir,'camera_preview.mat'),'result');
fprintf('Camera preview: power error %.3g, normalized signal error %.3g.\n',powerError,mapError);
fprintf('Illustrative lambda %.0f nm, f %.0f mm, amplitude waist %.2f mm.\n', ...
    optics.wavelength*1e9,optics.focalLength*1e3,optics.beamWaist*1e3);
disp(array2table(contrast,'RowNames',names));
end
