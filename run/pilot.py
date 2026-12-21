import sys

from sweep import case, matrix

matrix["loadings"]["high"] = float(sys.argv[1])
case("pilot" + sys.argv[1], 1, 200, "high", 0.001, 1.4)
