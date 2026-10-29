function [prediction, lifted] = predictEDMD(model, x0, horizon)
%PREDICTEDMD Linear propagation in the original lifted space, no relifting.
% prediction(h+1,j) = Psi(x0(j))*K^h*decoder, h=0,...,horizon.
% lifted is (horizon+1)-by-nSeeds-by-nObservables if requested.
% Predictions are not clipped: instability of the learned operator remains
% visible. Long-time pointwise forecasts of chaotic states are not expected.
validateattributes(horizon,{'numeric'},{'scalar','integer','nonnegative'});
P = buildDictionary(x0,model.dictionary,model.degree);
prediction = zeros(horizon+1,size(P,1));
if nargout > 1, lifted = zeros(horizon+1,size(P,1),size(P,2)); end
for h = 0:horizon
    prediction(h+1,:) = (P*model.decoder).';
    if nargout > 1, lifted(h+1,:,:) = reshape(P,1,size(P,1),size(P,2)); end
    if h < horizon, P = P*model.K; end
end
end
