function normalize_fibermaps, fmaps, cid

    compile_opt idl2

    if n_elements(fmaps) eq 0 then return, 0

    nfmap = n_elements(fmaps)

    ; ---------------------------------------------------------------
    ; Build union of all tags, preserving first-seen order.
    ; ---------------------------------------------------------------
    tags = tag_names((*fmaps[0])[0])

    for ifmap = 1, nfmap - 1 do begin

        fmap = *fmaps[ifmap]
        fmap_tags = tag_names(fmap[0])

        for itag = 0, n_elements(fmap_tags) - 1 do begin

            if total(strcmp(tags, fmap_tags[itag], /fold_case)) eq 0 then $
                tags = [tags, fmap_tags[itag]]

        endfor

    endfor

    ntags = n_elements(tags)

    ; ---------------------------------------------------------------
    ; Determine prototypes and maximum widths.
    ; ---------------------------------------------------------------
    prototypes = ptrarr(ntags)
    maxlen = lonarr(ntags)

    for itag = 0, ntags - 1 do begin

        found = 0B

        for ifmap = 0, nfmap - 1 do begin

            fmap = *fmaps[ifmap]
            fmap_tags = tag_names(fmap[0])

            idx = where(strcmp(fmap_tags, tags[itag], /fold_case), count)

            if count eq 0 then continue

            src_tag = idx[0]
            value = fmap[0].(src_tag)
            type = size(value, /type)

            ; First occurrence determines type and dimensions.
            if ~found then begin
                prototypes[itag] = ptr_new(value)
                found = 1B
            endif

            if strmatch(tags[itag], 'SDSS5_TARGET_FLAGS', /fold_case) then begin

                ; Width of the byte array in one row.
                thislen = n_elements(value)
                maxlen[itag] = maxlen[itag] > thislen

            endif else if type eq 7 then begin

                ; Maximum string length across all rows.
                for irow = 0L, n_elements(fmap) - 1 do begin
                    thislen = max(strlen(fmap[irow].(src_tag)))
                    maxlen[itag] = maxlen[itag] > thislen
                endfor

            endif

        endfor

    endfor

    ; ---------------------------------------------------------------
    ; Build canonical structure with missing-value defaults.
    ; ---------------------------------------------------------------
    for itag = 0, ntags - 1 do begin

        value = *prototypes[itag]
        type = size(value, /type)

        dims = size(value, /dimensions)
        ndims = size(value, /n_dimensions)

        if strmatch(tags[itag], 'SDSS5_TARGET_FLAGS', /fold_case) then begin

            ; Missing flags = 0.
            prototype = bytarr(maxlen[itag])

        endif else if type eq 7 then begin

            ; FITS strings need a consistent width.
            width = maxlen[itag] > 1L
            blank = string(replicate(32B, width))

            if ndims eq 0 then begin
                prototype = blank
            endif else begin
                prototype = make_array( $
                    dimension=dims, $
                    /string, $
                    value=blank $
                )
            endelse

        endif else if type eq 4 then begin

            ; FLOAT: missing = NaN.
            if ndims eq 0 then begin
                prototype = !values.f_nan
            endif else begin
                prototype = make_array( $
                    dimension=dims, /float, value=!values.f_nan)
            endelse

        endif else if type eq 5 then begin

            ; DOUBLE: missing = NaN.
            if ndims eq 0 then begin
                prototype = !values.d_nan
            endif else begin
                prototype = make_array( $
                    dimension=dims, /double, value=!values.d_nan)
            endelse

        endif else if (type eq 1) or (type eq 12) or $
                      (type eq 13) or (type eq 15) then begin

            ; BYTE and unsigned integers: missing = 0.
            prototype = value * 0

        endif else if (type eq 2) or (type eq 3) or $
                      (type eq 14) then begin

            ; Signed integers: missing = -999.
            ; Convert explicitly to preserve type and shape.
            if ndims eq 0 then begin
                case type of
                    2:  prototype = fix(-999)
                    3:  prototype = long(-999)
                    14: prototype = long64(-999)
                endcase
            endif else begin
                prototype = make_array( $
                    dimension=dims, $
                    type=type, $
                    value=-999 $
                )
            endelse

        endif else begin

            ; Other types retain their first-seen values.
            prototype = value

        endelse

        if itag eq 0 then begin

            canonical = create_struct(tags[itag], prototype)

        endif else begin

            canonical = struct_addtags( $
                canonical, create_struct(tags[itag], prototype) $
            )

        endelse

    endfor

    ; ---------------------------------------------------------------
    ; Allocate output with missing-value defaults.
    ; ---------------------------------------------------------------
    total_rows = 0L

    for ifmap = 0, nfmap - 1 do begin
        total_rows += n_elements(*fmaps[ifmap])
    endfor

    normalized = replicate(canonical, total_rows)

    ; ---------------------------------------------------------------
    ; Copy input rows by matching tag names.
    ; ---------------------------------------------------------------
    row = 0L

    for ifmap = 0, nfmap - 1 do begin

        fmap = *fmaps[ifmap]
        fmap_tags = tag_names(fmap[0])
        nrows = n_elements(fmap)

        for itag = 0, ntags - 1 do begin

            idx = where(strcmp(fmap_tags, tags[itag], /fold_case), count)

            ; Missing field: retain default value.
            if count eq 0 then continue

            src_tag = idx[0]

            for irow = 0L, nrows - 1 do begin

                value = fmap[irow].(src_tag)

                if strmatch(tags[itag], 'SDSS5_TARGET_FLAGS', /fold_case) then begin

                    ; Left-pad flags with zeros.
                    padded = bytarr(maxlen[itag])
                    nvalue = n_elements(value)

                    if nvalue gt 0 then begin
                        padded[maxlen[itag] - nvalue : $
                               maxlen[itag] - 1] = value
                    endif

                    normalized[row + irow].(itag) = padded

                endif else if size(value, /type) eq 7 then begin

                    ; Pad strings to the maximum FITS column width.
                    width = maxlen[itag] > 1L

                    ; STRING(value, FORMAT=...) with an explicit
                    ; A-width produces fixed-width character values.
                    fmt = '(A' + strtrim(string(width), 2) + ')'

                    normalized[row + irow].(itag) = $
                        string(value, format=fmt)

                endif else begin

                    normalized[row + irow].(itag) = value

                endelse

            endfor

        endfor

        row += nrows

    endfor

    ; ---------------------------------------------------------------
    ; Clean up pointers.
    ; ---------------------------------------------------------------
    for itag = 0, ntags - 1 do begin
        ptr_free, prototypes[itag]
    endfor

    return, normalized

end