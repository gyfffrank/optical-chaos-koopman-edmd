function slm = virtualSLM(initialPhase, options)
%VIRTUALSLM Stateful abstract SLM. Phase commands and state are in radians.
% Settling is a discrete per-command shortest-arc relaxation model.
% Quantization uses L equally spaced levels in [0,2*pi); L=0 disables it.
phase = mod(initialPhase,2*pi);
stream = RandStream('mt19937ar','Seed',options.seed+1);
wavefront = options.wavefrontRMS*randn(stream,size(phase));
slm.displayPhasePattern = @displayPattern;
slm.getPhase = @getPhase;
slm.resetToPhase = @resetToPhase;
    function displayPattern(command)
        validateattributes(command,{'numeric'},{'real','finite','size',size(phase)});
        target = mod(options.phaseScale*command + options.phaseOffset,2*pi);
        if options.phaseLevels > 0
            target = mod(round(target*options.phaseLevels/(2*pi)), ...
                options.phaseLevels)*2*pi/options.phaseLevels;
        end
        step = angle(exp(1i*(target-phase)));
        phase = mod(phase + options.settlingFraction*step,2*pi);
    end
    function value = getPhase()
        value = phase + wavefront;
    end
    function resetToPhase(safePhase)
        % Safe shutdown represents waiting for complete settling.
        if isscalar(safePhase), safePhase = safePhase*ones(size(phase)); end
        validateattributes(safePhase,{'numeric'},{'real','finite','size',size(phase)});
        phase = mod(safePhase,2*pi);
    end
end
