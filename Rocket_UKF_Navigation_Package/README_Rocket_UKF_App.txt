===========================================================================
  SOUNDING ROCKET UKF — GPS-DENIED TARGET ACCURACY APP v4 (PURE MATLAB)
===========================================================================

UPDATE IN v4:
  - Combined the two separate target plots into ONE single unified primary
    Impact Target Accuracy plot showing all three circles together:
      1. Pure IMU Only Circle (orange dashed + triangle)
      2. UKF (GPS Cal -> IMU Coast) Miss Circle (red solid + diamond)
      3. UKF 3-Sigma Confidence Circle (green dashed)
      4. True Impact Point Target Dot at (0, 0)
  - Added a "Plot View Scale" selector in the left panel so you can switch
    instantly between Fit All (IMU + UKF + 3-sigma), Fit Pure IMU & UKF,
    Zoom to UKF + 3-sigma, or Zoom to UKF Miss Circle without re-running.
  - Opens maximized (full screen) by default and cleanly clears all axes
    children on every run.

HOW TO RUN IN MATLAB:
  1. Extract all files into one folder.
  2. Set MATLAB's Current Folder to that folder.
  3. Run:
       >> Rocket_UKF_Mission_App
===========================================================================
