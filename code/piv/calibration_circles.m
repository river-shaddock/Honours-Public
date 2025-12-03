I = imread("/Volumes/sammy/river/piv/pivc/PIVC4/images/frame00025.jpg");

imagePoints = detectCircleGridPoints(I,[8 28], PatternType='symmetric');