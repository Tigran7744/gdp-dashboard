-- ============================================================
-- CameraMatch AutoSetup v6 for 3ds Max  (fast + auto-rotate)
-- Hough Transform + RANSAC + EXIF orientation detection
-- MAXScript 2016+
-- ============================================================

global cmv6_bmpPath     = ""
global cmv6_bgPath      = ""
global cmv6_bmpW        = 1280
global cmv6_bmpH        = 720
global cmv6_bmpRotation = 0
global cmv6_cam         = undefined
global cmv6_rollout     = undefined

-- ============================================================
-- EXIF orientation reader (binary JPEG parse)
-- Returns: 1=normal, 3=180deg, 6=90CW, 8=90CCW
-- ============================================================
fn cmv6_readExifOrientation filePath =
(
    local orient = 1
    local f = fopen filePath "rb"
    if f == undefined then return orient
    try
    (
        local b = readByte f #unsigned
        if b == undefined or b != 255 then ( fclose f; return orient )
        b = readByte f #unsigned
        if b == undefined or b != 216 then ( fclose f; return orient )
        local found = false
        while not found do
        (
            local hdr = readByte f #unsigned
            if hdr == undefined or hdr != 255 then exit
            local marker = readByte f #unsigned
            local lenHi  = readByte f #unsigned
            local lenLo  = readByte f #unsigned
            if marker == undefined or lenHi == undefined or lenLo == undefined then exit
            local segLen  = lenHi * 256 + lenLo - 2
            local segStart = ftell f
            if marker == 225 then
            (
                local e = #()
                for i = 1 to 6 do
                (
                    local eb = readByte f #unsigned
                    if eb == undefined then eb = 0
                    append e eb
                )
                if e[1]==69 and e[2]==120 and e[3]==105 and e[4]==102 and e[5]==0 and e[6]==0 then
                (
                    local tiffStart = ftell f
                    local tb1 = readByte f #unsigned
                    local tb2 = readByte f #unsigned
                    if tb1 != undefined and tb2 != undefined then
                    (
                        local le = (tb1 == 73 and tb2 == 73)
                        readByte f #unsigned; readByte f #unsigned
                        local o0 = readByte f #unsigned
                        local o1 = readByte f #unsigned
                        local o2 = readByte f #unsigned
                        local o3 = readByte f #unsigned
                        if o0 != undefined and o1 != undefined and o2 != undefined and o3 != undefined then
                        (
                            local ifdOff = if le then
                                o0 + o1*256 + o2*65536 + o3*16777216
                            else
                                o0*16777216 + o1*65536 + o2*256 + o3
                            fseek f (tiffStart + ifdOff) #seek_set
                            local n0 = readByte f #unsigned
                            local n1 = readByte f #unsigned
                            if n0 != undefined and n1 != undefined then
                            (
                                local nE = if le then n0 + n1*256 else n0*256 + n1
                                for i = 1 to nE do
                                (
                                    local t0 = readByte f #unsigned
                                    local t1 = readByte f #unsigned
                                    if t0 == undefined or t1 == undefined then exit
                                    local tag = if le then t0 + t1*256 else t0*256 + t1
                                    for j = 1 to 6 do readByte f #unsigned
                                    local v0 = readByte f #unsigned
                                    local v1 = readByte f #unsigned
                                    if v0 == undefined or v1 == undefined then exit
                                    readByte f #unsigned; readByte f #unsigned
                                    if tag == 274 then
                                    (
                                        orient = if le then v0 + v1*256 else v0*256 + v1
                                        found = true
                                        exit
                                    )
                                )
                            )
                        )
                    )
                )
            )
            fseek f (segStart + segLen) #seek_set
        )
    )
    catch ( )
    fclose f
    orient
)

-- ============================================================
-- Bitmap rotation (operates on small downsampled bitmaps)
-- ============================================================
fn cmv6_rotateBitmap90CW bmp =
(
    local w = bmp.width
    local h = bmp.height
    local out = bitmap h w
    local rows = #()
    for y = 0 to (h-1) do append rows (getPixels bmp [0, y] w)
    for out_y = 0 to (w-1) do
    (
        local newRow = #()
        local out_x = 0
        while out_x < h do
        (
            append newRow (rows[h - out_x][out_y + 1])
            out_x += 1
        )
        setPixels out [0, out_y] newRow
    )
    out
)

fn cmv6_rotateBitmap90CCW bmp =
(
    local w = bmp.width
    local h = bmp.height
    local out = bitmap h w
    local rows = #()
    for y = 0 to (h-1) do append rows (getPixels bmp [0, y] w)
    for out_y = 0 to (w-1) do
    (
        local newRow = #()
        local out_x = 0
        while out_x < h do
        (
            append newRow (rows[out_x + 1][w - out_y])
            out_x += 1
        )
        setPixels out [0, out_y] newRow
    )
    out
)

fn cmv6_rotateBitmap180 bmp =
(
    local w = bmp.width
    local h = bmp.height
    local out = bitmap w h
    for y = 0 to (h-1) do
    (
        local row = getPixels bmp [0, y] w
        local newRow = #()
        local x = w
        while x >= 1 do ( append newRow row[x]; x -= 1 )
        setPixels out [0, h-1-y] newRow
    )
    out
)

fn cmv6_applyRotation bmp degrees =
(
    if degrees == 90  then return (cmv6_rotateBitmap90CW  bmp)
    if degrees == 270 then return (cmv6_rotateBitmap90CCW bmp)
    if degrees == 180 then return (cmv6_rotateBitmap180   bmp)
    bmp
)

-- ============================================================
-- Downsample
-- ============================================================
fn cmv6_clamp v lo hi = (if v < lo then lo else if v > hi then hi else v)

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

-- ============================================================
-- Edge detection (Sobel)
-- ============================================================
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
        if rowPrev==undefined or rowCurr==undefined or rowNext==undefined then continue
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
            local gx = -r00+r02+(-2*r10)+(2*r12)+(-r20)+r22
            local gy = -r00+r20+(-2*r01)+(2*r21)+(-r02)+r22
            if sqrt(gx*gx as float + gy*gy as float) > threshold then append edgeMap [x, y]
        )
    )
    edgeMap
)

-- ============================================================
-- Hough Transform
-- ============================================================
fn cmv6_houghAccumulate edgePts imgW imgH numTheta: numRho: =
(
    if numTheta == unsupplied then numTheta = 90
    if numRho   == unsupplied then numRho   = 150
    local diagLen = sqrt((imgW*imgW + imgH*imgH) as float)
    local dTheta  = pi / numTheta
    local dRho    = (2.0 * diagLen) / numRho
    local acc = #()
    for i = 1 to (numTheta * numRho) do append acc 0
    local maxPts = 3000
    local step = if edgePts.count > maxPts then (edgePts.count / maxPts) else 1
    local idx2 = 1
    while idx2 <= edgePts.count do
    (
        local pt = edgePts[idx2]
        local px = pt.x - imgW/2.0
        local py = pt.y - imgH/2.0
        for ti = 1 to numTheta do
        (
            local theta = (ti - 1) * dTheta
            local rho   = px * cos(theta) + py * sin(theta)
            local ri    = cmv6_clamp (((rho + diagLen) / dRho) as integer + 1) 1 numRho
            acc[(ti-1)*numRho + ri] += 1
        )
        idx2 += step
    )
    local lines = #()
    for ti = 1 to numTheta do
        for ri = 1 to numRho do
            if acc[(ti-1)*numRho+ri] >= 8 then
                append lines #((ri-1)*dRho - diagLen, (ti-1)*dTheta)
    lines
)

-- ============================================================
-- RANSAC vanishing point
-- ============================================================
fn cmv6_lineIntersect r1 t1 r2 t2 =
(
    local a1=cos t1  local b1=sin t1
    local a2=cos t2  local b2=sin t2
    local det = a1*b2 - a2*b1
    if abs(det) < 1e-6 then return undefined
    [(r1*b2 - r2*b1)/det, (a1*r2 - a2*r1)/det]
)

fn cmv6_ransacVP lines maxIter: inlierDist: =
(
    if maxIter    == unsupplied then maxIter    = 100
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
        local vp = cmv6_lineIntersect lines[i1][1] lines[i1][2] lines[i2][1] lines[i2][2]
        if vp == undefined then continue
        local cnt = 0
        for li in lines do
            if abs(vp.x*cos(li[2]) + vp.y*sin(li[2]) - li[1]) < inlierDist then cnt += 1
        if cnt > bestInliers then ( bestInliers = cnt; bestVP = vp )
    )
    if bestVP != undefined then
    (
        local sx=0.0  local sy=0.0  local cnt=0
        for li in lines do
            if abs(bestVP.x*cos(li[2]) + bestVP.y*sin(li[2]) - li[1]) < inlierDist then
                ( sx += bestVP.x; sy += bestVP.y; cnt += 1 )
        if cnt > 0 then bestVP = [sx/cnt, sy/cnt]
    )
    bestVP
)

-- ============================================================
-- FOV from two vanishing points
-- ============================================================
fn cmv6_computeFOV vp1 vp2 imgW imgH =
(
    local cx  = imgW / 2.0
    local cy  = imgH / 2.0
    local dx1 = vp1.x - cx  local dy1 = vp1.y - cy
    local dx2 = vp2.x - cx  local dy2 = vp2.y - cy
    local fSq = -(dx1*dx2 + dy1*dy2)
    if fSq <= 0 then return #(50.0, 0.0, 0.0)
    local f = sqrt fSq
    #(2.0*(atan2 (imgW/2.0) f)*(180.0/pi), (cx-imgW/2.0)/imgW, (cy-imgH/2.0)/imgH)
)

-- ============================================================
-- Overlay bitmap
-- ============================================================
fn cmv6_drawLineOnBitmap bmp x0 y0 x1 y1 col =
(
    local dx=abs(x1-x0)  local dy=abs(y1-y0)
    local sx=if x0<x1 then 1 else -1
    local sy=if y0<y1 then 1 else -1
    local err=dx-dy  local cx=x0  local cy=y0  local s=0
    while s < 4000 do
    (
        if cx>=0 and cx<bmp.width and cy>=0 and cy<bmp.height then
            setPixels bmp [cx,cy] #(col)
        if cx==x1 and cy==y1 then exit
        local e2=2*err
        if e2>-dy then (err-=dy; cx+=sx)
        if e2< dx then (err+=dx; cy+=sy)
        s += 1
    )
)

fn cmv6_buildOverlay bmpPath vp1 vp2 horizY imgW imgH =
(
    local bmp = openBitmap bmpPath
    if bmp == undefined then return undefined
    if vp1 != undefined then
        for i = 1 to 8 do
        (
            local sx = (i as float / 9.0) * imgW
            cmv6_drawLineOnBitmap bmp (sx as integer) (imgH-1) (vp1.x as integer) (vp1.y as integer) (color 255 165 0)
        )
    if vp2 != undefined then
        for i = 1 to 8 do
        (
            local sx = (i as float / 9.0) * imgW
            cmv6_drawLineOnBitmap bmp (sx as integer) 0 (vp2.x as integer) (vp2.y as integer) (color 0 200 220)
        )
    if horizY != undefined then
        cmv6_drawLineOnBitmap bmp 0 (horizY as integer) (imgW-1) (horizY as integer) (color 255 255 0)
    bmp
)

-- ============================================================
-- Camera creation
-- ============================================================
fn cmv6_createCamera fovDeg lsX lsY camName: =
(
    if camName == unsupplied then camName = "CamMatch_AutoSetup"
    local cam = undefined
    try
    (
        cam = PhysicalCamera name:camName
        cam.targeted = false  cam.fov = fovDeg
        cam.lens_shift_x = lsX  cam.lens_shift_y = lsY
    )
    catch ( cam = FreeCamera name:camName; cam.fov = fovDeg )
    cam.pos      = [0, -500, 150]
    cam.rotation = (eulerAngles 85 0 0)
    cam
)

-- ============================================================
-- MAIN ROLLOUT UI
-- ============================================================
rollout cmv6_rollout "CameraMatch AutoSetup v6" width:305
(
    group "1. Photo / Background"
    (
        button btn_loadPhoto "Load Photo..." width:180 align:#left
        label  lbl_photoInfo "No photo loaded" align:#left
        label  lbl_rotInfo   "Rotation: none" align:#left
    )
    group "2. Camera Settings"
    (
        label   lbl_fov "FOV (horizontal):" align:#left
        spinner spn_fov "" range:[1,170,55] type:#float fieldwidth:55 align:#left
        label   lbl_fl  "Focal Length (mm):" align:#left
        spinner spn_fl  "" range:[1,500,35]  type:#float fieldwidth:55 align:#left
        checkbox chk_phys "Use Physical Camera" checked:true align:#left
    )
    group "3. Auto-Detect Vanishing Points"
    (
        label   lbl_et "Edge threshold:" align:#left
        spinner spn_et "" range:[5,100,30] type:#integer fieldwidth:45 align:#left
        label   lbl_hp "Hough peak min:" align:#left
        spinner spn_hp "" range:[5,100,8]  type:#integer fieldwidth:45 align:#left
        progressbar prg_det color:(color 0 150 220) value:0 height:6 width:280 align:#left
    )
    group "4. Horizon"
    (
        label   lbl_hd "Horizon Y (pixels from top):" align:#left
        spinner spn_hy "" range:[0,10000,360] type:#integer fieldwidth:65 align:#left
    )
    group "5. Scale Reference (optional)"
    (
        label   lbl_sd "Known distance (metres):" align:#left
        spinner spn_sd "" range:[0.01,10000,10] type:#float fieldwidth:65 align:#left
    )
    group "6. Actions"
    (
        progressbar prg_m    color:(color 0 200 100) value:0 height:10 width:280 align:#left
        label       lbl_st   "Ready" align:#left
        button      btn_match       ">> MATCH CAMERA"  width:280 height:30 align:#left
        button      btn_showOverlay "Show VP Overlay"  width:135 align:#left across:2
        button      btn_exportFBX   "Export FBX"       width:135 align:#right
    )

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
                -- Detect EXIF orientation
                cmv6_bmpRotation = 0
                local ext = toLower (getFilenameType f)
                if ext == ".jpg" or ext == ".jpeg" then
                (
                    local orient = cmv6_readExifOrientation f
                    if orient == 3 then cmv6_bmpRotation = 180
                    else if orient == 6 then cmv6_bmpRotation = 90
                    else if orient == 8 then cmv6_bmpRotation = 270
                )
                -- Swap W/H if rotated 90 or 270
                if cmv6_bmpRotation == 90 or cmv6_bmpRotation == 270 then
                (
                    local tmp = cmv6_bmpW
                    cmv6_bmpW = cmv6_bmpH
                    cmv6_bmpH = tmp
                )
                -- Create rotated background for viewport
                if cmv6_bmpRotation != 0 then
                (
                    lbl_st.text = "Rotating preview..."
                    local bmpS = cmv6_downsample bmp 800
                    local bmpR = cmv6_applyRotation bmpS cmv6_bmpRotation
                    close bmpS
                    local tmpPath = (getDir #temp) + "\\cmv6_bg_rot.jpg"
                    bmpR.filename = tmpPath
                    save bmpR
                    close bmpR
                    cmv6_bgPath = tmpPath
                )
                else
                    cmv6_bgPath = f
                close bmp
                local rotStr = if cmv6_bmpRotation == 0 then "none" else (cmv6_bmpRotation as string + " deg CW")
                lbl_rotInfo.text  = "Rotation: " + rotStr
                local wStr = cmv6_bmpW as string
                local hStr = cmv6_bmpH as string
                lbl_photoInfo.text = (filenameFromPath f) + " (" + wStr + "x" + hStr + ")"
                spn_hy.value = cmv6_bmpH / 2
                environmentMap = bitmapTexture filename:cmv6_bgPath
                useEnvironmentMap = true
                local sensorW = 36.0
                spn_fov.value = 2.0 * (atan2 (sensorW/2.0) spn_fl.value) * (180.0/pi)
                lbl_st.text = "Photo loaded."
            )
        )
    )

    on spn_fov changed val do
    (
        local sensorW = 36.0
        spn_fl.value = (sensorW / 2.0) / (tan (val * pi / 360.0))
        if cmv6_cam != undefined then try ( cmv6_cam.fov = val ) catch ()
    )

    on spn_fl changed val do
    (
        local sensorW = 36.0
        spn_fov.value = 2.0 * (atan2 (sensorW/2.0) val) * (180.0/pi)
    )

    on btn_match pressed do
    (
        if cmv6_bmpPath == "" or not doesFileExist cmv6_bmpPath do
        (
            messageBox "Please load a photo first." title:"CameraMatch"
            return undefined
        )
        lbl_st.text = "Opening photo..."  prg_m.value = 5
        local bmp = openBitmap cmv6_bmpPath
        if bmp == undefined do
        (
            messageBox "Cannot open bitmap." title:"CameraMatch"
            return undefined
        )
        lbl_st.text = "Downsampling..."  prg_m.value = 10
        local bmpSmall = cmv6_downsample bmp 800
        close bmp
        -- Apply rotation to small bitmap
        if cmv6_bmpRotation != 0 then
        (
            lbl_st.text = "Rotating..."  prg_m.value = 15
            local bmpRot = cmv6_applyRotation bmpSmall cmv6_bmpRotation
            close bmpSmall
            bmpSmall = bmpRot
        )
        local procW = bmpSmall.width
        local procH = bmpSmall.height
        local scaleX = cmv6_bmpW as float / procW
        local scaleY = cmv6_bmpH as float / procH
        lbl_st.text = "Building edge map..."  prg_m.value = 20
        local edges = cmv6_buildEdgeMap bmpSmall threshold:spn_et.value
        close bmpSmall
        lbl_st.text = "Hough Transform..."  prg_m.value = 40
        local hlines = cmv6_houghAccumulate edges procW procH
        lbl_st.text = "RANSAC VP1..."  prg_m.value = 55
        local vp1 = undefined
        local vp2 = undefined
        if hlines.count >= 2 then
        (
            vp1 = cmv6_ransacVP hlines
            local rem = #()
            if vp1 != undefined then
            (
                for li in hlines do
                    if abs(vp1.x*cos(li[2]) + vp1.y*sin(li[2]) - li[1]) >= 40.0 then append rem li
            )
            else rem = hlines
            lbl_st.text = "RANSAC VP2..."  prg_m.value = 68
            if rem.count >= 2 then vp2 = cmv6_ransacVP rem
        )
        if vp1 != undefined then vp1 = [vp1.x * scaleX, vp1.y * scaleY]
        if vp2 != undefined then vp2 = [vp2.x * scaleX, vp2.y * scaleY]
        lbl_st.text = "Computing FOV..."  prg_m.value = 78
        local res = #(spn_fov.value, 0.0, 0.0)
        if vp1 != undefined and vp2 != undefined then
            res = cmv6_computeFOV vp1 vp2 cmv6_bmpW cmv6_bmpH
        local fovDeg = res[1]
        local lsX    = res[2]
        local lsY    = res[3]
        spn_fov.value = fovDeg
        local sensorW = 36.0
        spn_fl.value = (sensorW / 2.0) / (tan (fovDeg * pi / 360.0))
        lbl_st.text = "Creating camera..."  prg_m.value = 88
        if cmv6_cam != undefined then
        (
            try ( delete cmv6_cam ) catch ()
            cmv6_cam = undefined
        )
        cmv6_cam = cmv6_createCamera fovDeg lsX lsY
        rendWidth  = cmv6_bmpW
        rendHeight = cmv6_bmpH
        environmentMap = bitmapTexture filename:cmv6_bgPath
        useEnvironmentMap = true
        viewport.setCamera cmv6_cam
        viewport.setType #view_camera
        prg_m.value = 100
        local fovStr = fovDeg as string
        lbl_st.text = "Done! FOV=" + fovStr + " deg"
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
        local lsXStr = lsX as string
        local lsYStr = lsY as string
        messageBox ("Camera matched!\n\nFOV: " + fovStr + " deg\nLens Shift X: " + lsXStr + "\nLens Shift Y: " + lsYStr + "\n\n" + vpStr) title:"CameraMatch Done"
    )

    on btn_showOverlay pressed do
    (
        if cmv6_bgPath == "" or not doesFileExist cmv6_bgPath then
            messageBox "Load a photo and run MATCH CAMERA first." title:"CameraMatch"
        else
        (
            lbl_st.text = "Building overlay..."
            local ovBmp = cmv6_buildOverlay cmv6_bgPath undefined undefined (spn_hy.value) cmv6_bmpW cmv6_bmpH
            if ovBmp != undefined then
            (
                display ovBmp
                lbl_st.text = "Overlay displayed."
            )
        )
    )

    on btn_exportFBX pressed do
    (
        local f = getSaveFileName caption:"Export FBX" types:"FBX (*.fbx)|*.fbx"
        if f != undefined then
        (
            exportFile f #noPrompt using:FBXEXP
            lbl_st.text = "FBX exported."
        )
    )
)

-- ============================================================
-- LAUNCH
-- ============================================================
(
    try ( destroyDialog cmv6_rollout ) catch ()
    local sw   = sysInfo.desktopSize.x
    local dlgW = 305
    local dlgX = sw - dlgW - 20
    local dlgY = 80
    if dlgX < 0 then dlgX = 0
    try ( createDialog cmv6_rollout width:dlgW pos:[dlgX, dlgY] )
    catch ( createDialog cmv6_rollout width:dlgW )
)
-- EOF
