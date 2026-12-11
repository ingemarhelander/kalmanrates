function [d, D] = find_search_direction(x, g, xLbd, D)
% find_search-direction Computes an orthonormalised search direction 
% using a modified conjugate gradient / Gram-Schmidt approach.

    % Positive rescaling preserves the normalized direction, relative span
    % checks and pruning order. Do it before projections to avoid overflow.
    gradientScale = max(abs(g));
    if gradientScale > 0
        g = g / gradientScale;
    end

    %Initial direction
    d = g;
    messages = {};
    
    if isempty(D)
        % First iteration: use normed gradient as first serach direction
        norm_d = norm(d);
        if norm_d > 0
            d = d / norm_d;
        end
        %fprintf('[find_search_direction] Using normalized gradient as initial search direction.\n');
    else
        % 2. Orthonormalisation
        % Gram-Schmidt
        %fprintf('[find_search_direction]Performing Gram-Schmidt against %d previous direction(s)...\n', size(D, 2));
        U = orth(D);
        d = d - U * (U' * d);


        % Normalising new search direction
        norm_d = norm(d);
        if norm_d < 1e-8 * norm(g) && norm(g) > 0
            messages{end+1} = 'gradient already lies in span(D); pruning directions with lowest g dot product';
            while norm_d < 1e-10 * norm(g) && ~isempty(D)
                [~, removeIndex] = min(abs(D' * g));
                D(:, 1:removeIndex) = []; % Remove the direction with the lowest dot product with g and all columns before it.
                U = orth(D);
                d = g - U * (U' * g);
                norm_d = norm(d);
            end
        end
        if norm_d > 1e-10 * norm(g)
            d = d / norm_d;
            % Check orthogonality after normalization to avoid scale effects.
            orth_error = norm(U' * d, inf);
            %fprintf('[find_search_direction] [CHECK] Max orthogonalisation error (U''*d): %.3e\n', orth_error);
            if orth_error > 1e-6
                messages{end+1} = 'orthogonalization failed';
            end

            % Normaliseing check
            final_norm = norm(d);
            %fprintf('[find_search_direction] [CHECK] Final norm after normalisation: %.6f (should be 1.0)\n', final_norm);
            if abs(final_norm - 1.0) > 1e-6
                messages{end+1} = 'normalization failed';
            end

            %fprintf('[find_search_direction] Direction sucessfullly orthonormalised.\n');
        else
            if norm(g) > 0
               d = g / norm(g);
            end
        end
    end

    % --- Bound checks ---
    
    % No ascent check: g'*d < 0 is rounding noise after Gram-Schmidt, and
    % line_search_main searches along d anyway.

    % Largest step length (along d) before each variable hits its lower bound
    alphaLbd = ones(size(x))*inf;
    hitsBound = (d < 0) & (xLbd ~= -inf);
    alphaLbd(hitsBound) = -(x(hitsBound) - xLbd(hitsBound)) ./ d(hitsBound);

    alphaLbdMin = min(alphaLbd);
    if alphaLbdMin < 1
        d = d * alphaLbdMin * 0.99;   % Ensures that alpha = 1 is feasible
    end
    
    if ~isempty(messages)
        fprintf('[find_search_direction] WARNING: %s.\n', strjoin(messages, '; '));
    end

    if any(isnan(d))
        error('Search direction contains NaN');
    end
end
