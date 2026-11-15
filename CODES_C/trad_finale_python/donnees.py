import math
import numpy as np

class Donnees:
    def __init__(self, *args):
        self.nbligne = 0
        self.nbcol = 0
        self.unitex = "Default"
        self.unitey = "Default"
        self.filename = ""
        self.x = np.array([])
        self.y = np.array([[]])
        self.nom = []

        if len(args) == 1 and isinstance(args[0], str):
            self.load_from_file(args[0])
        elif len(args) >= 6:
            self.nbligne = args[0]
            self.nbcol = args[1]
            self.unitex = args[2]
            self.unitey = args[3]
            self.nom = args[4]
            self.x = np.array(args[5])
            self.y = np.array(args[6])
        elif len(args) == 5:
            self.create_histogram_init(args[0], args[1], args[2], args[3], args[4])

    def load_from_file(self, filename):
        self.filename = filename
        try:
            with open(filename, 'r') as f:
                lines = [line.strip() for line in f if line.strip()]
            
            self.unitex = lines[6] if len(lines) > 6 else "Default"
            self.unitey = lines[7] if len(lines) > 7 else "Default"
            
            parts = lines[8].split()
            self.nbligne = int(parts[0])
            self.nbcol = int(parts[1]) - 1 
            self.nom = [lines[10 + j] for j in range(self.nbcol)]
                
            data_start_idx = 10 + self.nbcol + 1
            x_list = []
            y_lists = [[] for _ in range(self.nbcol)]
            
            for idx in range(data_start_idx, data_start_idx + self.nbligne):
                if idx < len(lines):
                    vals = [float(v) for v in lines[idx].split()]
                    if vals:
                        x_list.append(vals[0])
                        for j in range(self.nbcol):
                            y_lists[j].append(vals[j+1] if j+1 < len(vals) else 0.0)
                            
            self.x = np.array(x_list)
            self.y = np.array(y_lists)
            self.nbligne = len(self.x)
        except Exception as e:
            print(f"Erreur lors de la lecture du fichier {filename}: {e}")

    def create_histogram_init(self, nbligne, min_val, max_val, unitex, linlog):
        self.nbligne = nbligne
        self.nbcol = 3
        self.unitex = unitex
        self.unitey = "Default"
        self.x = np.zeros(nbligne)
        self.y = np.zeros((3, nbligne))
        self.nom = ["Default", "Default", "Default"]

        if linlog == "Lin":
            deltax = (max_val - min_val) / (nbligne - 1)
            self.x[0] = min_val
            self.y[0][0] = deltax
            for i in range(nbligne - 1):
                self.x[i+1] = self.x[i] + deltax
                self.y[0][i+1] = deltax
            self.y[1][0] = min_val + deltax / 2.0
            for i in range(1, nbligne - 1):
                self.y[1][i] = self.y[1][i-1] + deltax
            self.y[1][nbligne-1] = self.x[nbligne-1]
        elif linlog == "Log":
            deltax = (math.log(max_val) - math.log(min_val)) / (nbligne - 1)
            self.x[0] = min_val
            self.y[0][0] = self.x[0] * math.exp(deltax) - self.x[0]
            for i in range(nbligne - 1):
                self.x[i+1] = self.x[i] * math.exp(deltax)
                self.y[0][i+1] = self.x[i+1] * math.exp(deltax) - self.x[i+1]
            self.y[1][0] = math.exp((math.log(self.x[0]) + math.log(self.x[1])) / 2.0)
            for i in range(1, nbligne - 1):
                self.y[1][i] = math.exp((math.log(self.x[i]) + math.log(self.x[i+1])) / 2.0)
            self.y[1][nbligne-1] = self.x[nbligne-1]

    def fast_y_from_x(self, numbery, numberx, x_val, x_log=False, y_log=False, extra_low_null=False, extra_high_null=False):
        tabx = self.y[numberx-1] if numberx != 0 else self.x
        taby = self.y[numbery-1]
        
        N = self.nbligne
        xmin, xmax = tabx[0], tabx[N-1]
        ymin, ymax = taby[0], taby[N-1]

        if x_val <= xmin:
            return 0.0 if extra_low_null else ymin
        if x_val >= xmax:
            return 0.0 if extra_high_null else ymax

        imin, imax = 0, N - 1
        while (imax - imin) > 1:
            icurrent = (imin + imax) // 2
            if x_val < tabx[icurrent]:
                imax = icurrent
            else:
                imin = icurrent

        x1, x2 = tabx[imin], tabx[imax]
        y1, y2 = taby[imin], taby[imax]

        if not x_log:
            if not y_log:
                a = (y2 - y1) / (x2 - x1) if x2 != x1 else 0.0
                return a * (x_val - x1) + y1
            else:
                if y1 > 0 and y2 > 0 and x2 != x1:
                    a = (math.log(y2) - math.log(y1)) / (x2 - x1)
                    return math.exp(a * (x_val - x1) + math.log(y1))
                a = (y2 - y1) / (x2 - x1) if x2 != x1 else 0.0
                return a * (x_val - x1) + y1
        else:
            if not y_log:
                if x1 > 0 and x2 > 0 and x2 != x1:
                    a = (y2 - y1) / (math.log(x2) - math.log(x1))
                    return a * (math.log(x_val) - math.log(x1)) + y1
                a = (y2 - y1) / (x2 - x1) if x2 != x1 else 0.0
                return a * (x_val - x1) + y1
            else:
                if x1 > 0 and x2 > 0 and y1 > 0 and y2 > 0 and x2 != x1:
                    a = (math.log(y2) - math.log(y1)) / (math.log(x2) - math.log(x1))
                    return math.exp(a * (math.log(x_val) - math.log(x1)) + math.log(y1))
                a = (y2 - y1) / (x2 - x1) if x2 != x1 else 0.0
                return a * (x_val - x1) + y1