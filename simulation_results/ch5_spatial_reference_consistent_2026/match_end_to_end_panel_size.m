function match_end_to_end_panel_size(panel_stem, reference_stem)
    panel_eps = [panel_stem, '.eps'];
    panel_png = [panel_stem, '.png'];
    source = fileread(panel_eps);
    panel_box = read_bbox(source);
    reference_box = read_bbox(fileread([reference_stem, '.eps']));
    panel_size = panel_box(3:4) - panel_box(1:2);
    reference_size = reference_box(3:4) - reference_box(1:2);
    if ~isequal(panel_size, reference_size)
        scale = min(reference_size ./ panel_size);
        offset = (reference_size - scale * panel_size) / 2 - scale * panel_box(1:2);
        bounds = sprintf('%%%%BoundingBox: 0 0 %d %d', reference_size);
        source = regexprep(source, '(?m)^%%BoundingBox:[^\r\n]*', bounds, 'once');
        transform = sprintf('%.12g %.12g translate\n%.12g %.12g scale\n', ...
            offset, scale, scale);
        source = regexprep(source, '%%BeginPageSetup\r?\n', ...
            ['%%BeginPageSetup', newline, transform], 'once');
        file_id = fopen(panel_eps, 'w');
        assert(file_id >= 0, 'Cannot open the EPS panel for writing.');
        close_file = onCleanup(@() fclose(file_id));
        fwrite(file_id, source, 'char');
    end

    target = imfinfo([reference_stem, '.png']);
    [pixels, ~, opacity] = imread(panel_png);
    panel_pixels = [size(pixels, 1), size(pixels, 2)];
    target_pixels = [target.Height, target.Width];
    if ~isequal(panel_pixels, target_pixels)
        scale = min(target_pixels ./ panel_pixels);
        resized = imresize(pixels, max(1, floor(scale * panel_pixels)));
        lead = floor((target_pixels - [size(resized, 1), size(resized, 2)]) / 2);
        rows = lead(1) + (1:size(resized, 1));
        columns = lead(2) + (1:size(resized, 2));
        canvas = repmat(intmax(class(pixels)), [target_pixels, size(pixels, 3)]);
        if ~isempty(opacity)
            alpha = im2double(imresize(opacity, [size(resized, 1), size(resized, 2)]));
            resized = cast(double(resized) .* alpha + double(intmax(class(pixels))) .* (1 - alpha), ...
                'like', pixels);
        end
        canvas(rows, columns, :) = resized;
        imwrite(canvas, panel_png, 'ResolutionUnit', 'meter', ...
            'XResolution', target.XResolution, 'YResolution', target.YResolution);
    end
end

function bounds = read_bbox(source)
    fields = regexp(source, '(?m)^%%BoundingBox:\s*(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)', ...
        'tokens', 'once');
    assert(~isempty(fields), 'EPS bounding box is missing.');
    bounds = str2double(fields);
end
