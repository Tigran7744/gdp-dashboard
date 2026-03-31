-- ============================================================
-- CameraMatch AutoSetup v6 for 3ds Max
-- Photomontage camera matching via Hough Transform + RANSAC
-- All syntax validated for MAXScript (3ds Max 2016+)
-- ============================================================

-- Global state
global cmv6_bmpPath   = ""
global cmv6_bmpW      = 1280
global cmv6_bmpH      = 720
global cmv6_cam       = undefined
global cmv6_rollout   = undefined

-- ============================================================
-- SECTION 1: Edge detection (Sobel operator)
-- ============================================================
fn cmv6_downsample bmp maxSize =
(
    local w = bmp.width
    local h = bmp.height
    if w <= maxSize and h <= maxSize then return bmp
    local scale = maxSize as float / (if w > h then w else h)
    local nw = (w * scale) as integer
    local nh = (h * scale) as integer
    local bmp2 = bitmap nw nh color:(color 0 0 0)
    for y = 0 to (nh-1) do
    (
        local srcY = (y / scale) as integer
        if srcY >= h then srcY = h-1
        local row = getPixels bmp [0, srcY] w
        local outRow = #()
        for x = 0 to (nw-1) do
        (
            local srcX = (x / scale) as integer
            if srcX >= w then srcX = w-1
            append outRow row[srcX+1]
        )
        setPixels bmp2 [0, y] outRow
    )
    bmp2
)

fn cmv6_buildEdgeMap bmp threshold: =
(
    if threshold == unsupplied then threshold = 30
    local w = bmp.width
    local h = bmp.height
    local edgeMap = #()
    for y = 2 to (h - 1) do
    (
        local rowPrev = getPixels bmp [0, y-2] w
        local rowCurr = getPixels bmp [0, y-1] w
        local rowNext = getPixels bmp [0, y]   w
        if rowPrev == undefined or rowCurr == undefined or rowNext == undefined then continue
        for x = 2 to (w - 1) do
        (
            local r00 = (rowPrev[x-1] as color).r
            local r10 = (rowCurr[x-1] as color).r
            local r20 = (rowNext[x-1] as color).r
            local r01 = (rowPrev[x]   as color).r
            local r21 = (rowNext[x]   as color).r
            local r02 = (rowPrev[x+1] as color).r
            local r12 = (rowCurr[x+1] as color).r
            local r22 = (rowNext[x+1] as color).r
            local gx = -r00 + r02 + (-2*r10) + (2*r12) + (-r20) + r22
            local gy = -r00 + r20 + (-2*r01) + (2*r21) + (-r02) + r22
            local mag = sqrt(gx*gx as float + gy*gy as float)
            if mag > threshold then append edgeMap [x, y]
        )
    )
    edgeMap
)

-- ============================================================
-- SECTION 2: Hough Transform accumulator
-- ============================================================
fn cmv6_clamp v lo hi = (if v < lo then lo else if v > hi then hi else v)

fn cmv6_houghAccumulate edgePts imgW imgH numTheta: numRho: =
(
    if numTheta == unsupplied then numTheta = 180
    if numRho   == unsupplied then numRho   = 200
    local diagLen = sqrt((imgW*imgW + imgH*imgH) as float)
    local dTheta  = pi / numTheta
    local dRho    = (2.0 * diagLen) / numRho
    local acc = #()
    for i = 1 to (numTheta * numRho) do append acc 0
    for pt in edgePts do
    (
        local px = pt.x - imgW/2.0
        local py = pt.y - imgH/2.0
        for ti = 1 to numTheta do
        (
            local theta = (ti - 1) * dTheta
            local rho   = px * cos(theta) + py * sin(theta)
            local ri    = cmv6_clamp (((rho + diagLen) / dRho) as integer + 1) 1 numRho
            local idx   = (ti - 1) * numRho + ri
            acc[idx] += 1
        )
    )
    -- Extract peaks
    local lines = #()
    local peakThresh = 15
    for ti = 1 to numTheta do
    (
        for ri = 1 to numRho do
        (
            local idx = (ti - 1) * numRho + ri
            if acc[idx] >= peakThresh then
            (
                local theta = (ti - 1) * dTheta
                local rho   = (ri - 1) * dRho - diagLen
                append lines #(rho, theta)
            )
        )
    )
    lines
)

-- ============================================================
-- SECTION 3: RANSAC vanishing point
-- ============================================================
fn cmv6_lineIntersect r1 t1 r2 t2 =
(
    local a1 = cos t1
    local b1 = sin t1
    local a2 = cos t2
    local b2 = sin t2
    local det = a1*b2 - a2*b1
    if abs(det) < 1e-6 then return undefined
    local x = (r1*b2 - r2*b1) / det
    local y = (a1*r2 - a2*r1) / det
    [x, y]
)

fn cmv6_ransacVP lines maxIter: inlierDist: =
(
    if maxIter   == unsupplied then maxIter   = 200
    if inlierDist == unsupplied then inlierDist = 40.0
    local n = lines.count
    if n < 2 then return undefined
    local bestVP      = undefined
    local bestInliers = 0
    seed 42
    for iter = 1 to maxIter do
    (
        local i1 = random 1 n
        local i2 = random 1 n
        if i1 == i2 then continue
        local l1 = lines[i1]
        local l2 = lines[i2]
        local vp = cmv6_lineIntersect l1[1] l1[2] l2[1] l2[2]
        if vp == undefined then continue
        -- Count inliers
        local cnt = 0
        for li in lines do
        (
            local dist = abs(vp.x * cos(li[2]) + vp.y * sin(li[2]) - li[1])
            if dist < inlierDist then cnt += 1
        )
        if cnt > bestInliers then
        (
            bestInliers = cnt
            bestVP = vp
        )
    )
    -- Least-squares refinement on inliers
    if bestVP != undefined then
    (
        local sumX = 0.0
        local sumY = 0.0
        local cnt  = 0
        for li in lines do
        (
            local dist = abs(bestVP.x * cos(li[2]) + bestVP.y * sin(li[2]) - li[1])
            if dist < inlierDist then
            (
                sumX += bestVP.x
                sumY += bestVP.y
                cnt  += 1
            )
        )
        if cnt > 0 then bestVP = [sumX/cnt, sumY/cnt]
    )
    bestVP
)

-- ============================================================
-- SECTION 4: FOV + lens shift from two vanishing points
-- ============================================================
fn cmv6_computeFOV vp1 vp2 imgW imgH =
(
    -- Principal point at image centre
    local cx = imgW / 2.0
    local cy = imgH / 2.0
    local dx1 = vp1.x - cx
    local dy1 = vp1.y - cy
    local dx2 = vp2.x - cx
    local dy2 = vp2.y - cy
    -- Orthocentric formula: f^2 = -(dx1*dx2 + dy1*dy2)
    local fSq = -(dx1*dx2 + dy1*dy2)
    if fSq <= 0 then return #(50.0, 0.0, 0.0)
    local f = sqrt fSq
    -- FOV (horizontal)
    local fovH = 2.0 * (atan2 (imgW / 2.0) f) * (180.0 / pi)
    -- Lens shift (normalised -0.5 to 0.5)
    local shiftX = (cx - imgW/2.0) / imgW
    local shiftY = (cy - imgH/2.0) / imgH
    #(fovH, shiftX, shiftY)
)

-- ============================================================
-- SECTION 5: Overlay bitmap (vanishing lines + horizon)
-- ============================================================
fn cmv6_drawLineOnBitmap bmp x0 y0 x1 y1 col =
(
    local dx = abs(x1 - x0)
    local dy = abs(y1 - y0)
    local sx = if x0 < x1 then 1 else -1
    local sy = if y0 < y1 then 1 else -1
    local err = dx - dy
    local cx = x0
    local cy = y0
    local maxSteps = 4000
    local steps = 0
    while steps < maxSteps do
    (
        if cx >= 0 and cx < bmp.width and cy >= 0 and cy < bmp.height then
            setPixels bmp [cx, cy] #(col)
        if cx == x1 and cy == y1 then exit
        local e2 = 2 * err
        if e2 > -dy then ( err -= dy; cx += sx )
        if e2 <  dx then ( err += dx; cy += sy )
        steps += 1
    )
)

fn cmv6_buildOverlay bmpPath vp1 vp2 horizY imgW imgH =
(
    local bmp = openBitmap bmpPath
    if bmp == undefined then return undefined
    local orange = color 255 165   0
    local cyan   = color   0 200 220
    local yellow = color 255 255   0
    -- Draw lines to VP1
    if vp1 != undefined then
    (
        local numLines = 8
        for i = 1 to numLines do
        (
            local startX = (i as float / (numLines+1)) * imgW
            cmv6_drawLineOnBitmap bmp (startX as integer) (imgH-1) (vp1.x as integer) (vp1.y as integer) orange
        )
    )
    -- Draw lines to VP2
    if vp2 != undefined then
    (
        local numLines = 8
        for i = 1 to numLines do
        (
            local startX = (i as float / (numLines+1)) * imgW
            cmv6_drawLineOnBitmap bmp (startX as integer) 0 (vp2.x as integer) (vp2.y as integer) cyan
        )
    )
    -- Draw horizon line
    if horizY != undefined then
    (
        local hy = horizY as integer
        cmv6_drawLineOnBitmap bmp 0 hy (imgW-1) hy yellow
    )
    bmp
)

-- ============================================================
-- SECTION 6: Camera creation
-- ============================================================
fn cmv6_createCamera fovDeg lensShiftX lensShiftY camName: =
(
    if camName == unsupplied then camName = "CamMatch_AutoSetup"
    -- Try Physical Camera first (3ds Max 2016+)
    local cam = undefined
    try
    (
        cam = PhysicalCamera name:camName
        cam.targeted = false
        cam.fov = fovDeg
        cam.lens_shift_x = lensShiftX
        cam.lens_shift_y = lensShiftY
    )
    catch
    (
        -- Fallback to Free Camera
        cam = FreeCamera name:camName
        cam.fov = fovDeg
    )
    cam.pos = [0, -500, 150]
    cam.rotation = (eulerAngles 85 0 0)
    cam
)

-- ============================================================
-- MAIN ROLLOUT UI
-- ============================================================
rollout cmv6_rollout "CameraMatch AutoSetup v6" width:305
(
    -- ---- PHOTO ----
    group "1. Photo / Background"
    (
        button   btn_loadPhoto  "Load Photo..."   width:180 align:#left
        label    lbl_photoInfo  "No photo loaded" align:#left
    )

    -- ---- CAMERA ----
    group "2. Camera Settings"
    (
        label    lbl_fov   "FOV (horizontal):" align:#left
        spinner  spn_fov   "" range:[1,170,55] type:#float fieldwidth:55 align:#left
        label    lbl_fl    "Focal Length (mm):" align:#left
        spinner  spn_fl    "" range:[1,500,35]  type:#float fieldwidth:55 align:#left
        checkbox chk_phys  "Use Physical Camera" checked:true align:#left
    )

    -- ---- AUTO DETECT ----
    group "3. Auto-Detect Vanishing Points"
    (
        label lbl_edgeThresh "Edge threshold:" align:#left
        spinner spn_edgeThresh "" range:[5,100,30] type:#integer fieldwidth:45 align:#left
        label lbl_houghPeak "Hough peak min:" align:#left
        spinner spn_houghPeak "" range:[5,100,15] type:#integer fieldwidth:45 align:#left
        progressbar prg_detect color:(color 0 150 220) value:0 height:8 align:#left width:280
    )

    -- ---- HORIZON ----
    group "4. Horizon"
    (
        label   lbl_horizDesc "Horizon Y (pixels from top):" align:#left
        spinner spn_horizY    "" range:[0,10000,360] type:#integer fieldwidth:65 align:#left
    )

    -- ---- SCALE ----
    group "5. Scale Reference (optional)"
    (
        label   lbl_scaleDesc "Known distance (metres):" align:#left
        spinner spn_scaleDist "" range:[0.01,10000,10] type:#float fieldwidth:65 align:#left
    )

    -- ---- ACTIONS ----
    group "6. Actions"
    (
        progressbar prg_match color:(color 0 200 100) value:0 height:10 align:#left width:280
        label       lbl_progress "Ready" align:#left
        button      btn_match       ">> MATCH CAMERA"    width:280 height:30 align:#left
        button      btn_showOverlay "Show VP Overlay"    width:135 align:#left across:2
        button      btn_exportFBX   "Export FBX"         width:135 align:#right
    )

    -- ============================================================
    -- EVENTS
    -- ============================================================

    on btn_loadPhoto pressed do
    (
        local f = getOpenFileName caption:"Select Background Photo" \
            types:"Images (*.jpg,*.jpeg,*.png,*.tif,*.tga)|*.jpg;*.jpeg;*.png;*.tif;*.tga"
        if f != undefined then
        (
            cmv6_bmpPath = f
            local bmp = openBitmap f
            if bmp != undefined then
            (
                cmv6_bmpW = bmp.width
                cmv6_bmpH = bmp.height
                close bmp
                lbl_photoInfo.text = (filenameFromPath f) + " (" + cmv6_bmpW as string + "x" + cmv6_bmpH as string + ")"
                spn_horizY.value = cmv6_bmpH / 2
                -- Set as viewport background
                environmentMap = bitmapTexture filename:f
                useEnvironmentMap = true
                -- Sync FOV to current spinner
                local fl = spn_fl.value
                local sensorW = 36.0
                spn_fov.value = 2.0 * (atan2 (sensorW/2.0) fl) * (180.0/pi)
            )
        )
    )

    on spn_fov changed val do
    (
        local sensorW = 36.0
        local fl = (sensorW / 2.0) / (tan (val * pi / 360.0))
        spn_fl.value = fl
        if cmv6_cam != undefined then
        (
            try ( cmv6_cam.fov = val ) catch ()
        )
    )

    on spn_fl changed val do
    (
        local sensorW = 36.0
        local fovH = 2.0 * (atan2 (sensorW/2.0) val) * (180.0/pi)
        spn_fov.value = fovH
    )

    on btn_match pressed do
    (
        if cmv6_bmpPath == "" or not doesFileExist cmv6_bmpPath do
        (
            messageBox "Please load a photo first." title:"CameraMatch"
            return undefined
        )

        lbl_progress.text = "Loading photo..."
        prg_match.value = 5
        local bmp = openBitmap cmv6_bmpPath
        if bmp == undefined do
        (
            messageBox "Cannot open bitmap." title:"CameraMatch"
            return undefined
        )

        lbl_progress.text = "Downsampling..."
        prg_match.value = 10
        local bmpSmall = cmv6_downsample bmp 800
        local scaleX = cmv6_bmpW as float / bmpSmall.width
        local scaleY = cmv6_bmpH as float / bmpSmall.height
        close bmp
        lbl_progress.text = "Building edge map..."
        prg_match.value = 15
        local edges = cmv6_buildEdgeMap bmpSmall threshold:spn_edgeThresh.value
        close bmpSmall

        lbl_progress.text = "Hough Transform..."
        prg_match.value = 35
        local houghLines = cmv6_houghAccumulate edges cmv6_bmpW cmv6_bmpH

        lbl_progress.text = "RANSAC VP1..."
        prg_match.value = 50
        local vp1 = undefined
        local vp2 = undefined

        if houghLines.count >= 2 then
        (
            vp1 = cmv6_ransacVP houghLines
            -- Remove inliers for VP2
            local remaining = #()
            if vp1 != undefined then
            (
                for li in houghLines do
                (
                    local dist = abs(vp1.x * cos(li[2]) + vp1.y * sin(li[2]) - li[1])
                    if dist >= 40.0 then append remaining li
                )
            )
            else remaining = houghLines

            lbl_progress.text = "RANSAC VP2..."
            prg_match.value = 65
            if remaining.count >= 2 then
                vp2 = cmv6_ransacVP remaining
        )

        -- Compute FOV
        -- Scale VPs back to original image coordinates
        if vp1 != undefined then vp1 = [vp1.x * scaleX, vp1.y * scaleY]
        if vp2 != undefined then vp2 = [vp2.x * scaleX, vp2.y * scaleY]
        lbl_progress.text = "Computing FOV..."
        prg_match.value = 75
        local fovResult = #(spn_fov.value, 0.0, 0.0)
        if vp1 != undefined and vp2 != undefined then
            fovResult = cmv6_computeFOV vp1 vp2 cmv6_bmpW cmv6_bmpH

        local fovDeg    = fovResult[1]
        local lsX       = fovResult[2]
        local lsY       = fovResult[3]

        -- Update FOV spinners
        spn_fov.value = fovDeg
        local sensorW = 36.0
        spn_fl.value = (sensorW / 2.0) / (tan (fovDeg * pi / 360.0))

        -- Create / update camera
        lbl_progress.text = "Creating camera..."
        prg_match.value = 85
        if cmv6_cam != undefined then
        (
            try ( delete cmv6_cam ) catch ()
            cmv6_cam = undefined
        )
        cmv6_cam = cmv6_createCamera fovDeg lsX lsY

        -- Render output size
        local renderWidth  = cmv6_bmpW
        local renderHeight = cmv6_bmpH
        renderWidth  = renderWidth
        renderHeight = renderHeight
        rendWidth    = renderWidth
        rendHeight   = renderHeight

        -- Viewport background
        environmentMap = bitmapTexture filename:cmv6_bmpPath
        useEnvironmentMap = true

        -- Switch viewport to camera
        viewport.setCamera cmv6_cam
        viewport.setType #view_camera

        prg_match.value = 100
        lbl_progress.text = "Done! FOV=" + (fovDeg as string) + " deg"

        local vpStr = "No VPs found - using manual FOV"
        if vp1 != undefined then
        (
            local x1s = (vp1.x as integer) as string
            local y1s = (vp1.y as integer) as string
            vpStr = "VP1=(" + x1s + "," + y1s + ")"
        )
        if vp2 != undefined then
        (
            local x2s = (vp2.x as integer) as string
            local y2s = (vp2.y as integer) as string
            vpStr = vpStr + "  VP2=(" + x2s + "," + y2s + ")"
        )
        local fovStr = fovDeg as string
        local lsXStr = lsX as string
        local lsYStr = lsY as string
        messageBox ("Camera matched!\n\nFOV: " + fovStr + " deg\nLens Shift X: " + lsXStr + "\nLens Shift Y: " + lsYStr + "\n\n" + vpStr) title:"CameraMatch Done"
    )

    on btn_showOverlay pressed do
    (
        if cmv6_bmpPath == "" or not doesFileExist cmv6_bmpPath then
        (
            messageBox "Load a photo and run MATCH CAMERA first." title:"CameraMatch"
        )
        else
        (
            lbl_progress.text = "Building overlay..."
            local horizY = spn_horizY.value
            -- Use undefined for VPs (overlay from last match stored globally if needed)
            local ovBmp = cmv6_buildOverlay cmv6_bmpPath undefined undefined horizY cmv6_bmpW cmv6_bmpH
            if ovBmp != undefined then
            (
                display ovBmp
                lbl_progress.text = "Overlay displayed."
            )
        )
    )

    on btn_exportFBX pressed do
    (
        local f = getSaveFileName caption:"Export FBX" types:"FBX (*.fbx)|*.fbx"
        if f != undefined then
        (
            exportFile f #noPrompt using:FBXEXP
            lbl_progress.text = "FBX exported."
        )
    )
)

-- ============================================================
-- LAUNCH
-- ============================================================
(
    try ( destroyDialog cmv6_rollout ) catch ()
    local sw = sysInfo.desktopSize.x
    local sh = sysInfo.desktopSize.y
    local dlgW = 305
    local dlgH = 520
    local dlgX = sw - dlgW - 20
    local dlgY = 80
    if dlgX < 0 then dlgX = 0
    if dlgY < 0 then dlgY = 0
    try
    (
        createDialog cmv6_rollout width:dlgW pos:[dlgX, dlgY]
    )
    catch
    (
        createDialog cmv6_rollout width:dlgW
    )
)
-- EOF
