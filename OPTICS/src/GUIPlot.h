void GUIMove(TCanvas *pCanvas, double x, double y, int FS);
void GUIDraw(TCanvas *pCanvas, double x, double y, int FS);
void GUIWrite(TCanvas *pCanvas, double x, double y, String title, int FS);
double GUISize(double size, int ID);
int GUIFont(TCanvas *pCanvas, int Size, AnsiString Name, int FS);
int  GUIFont(TCanvas *pCanvas, TColor Col, int Size, AnsiString Name, int FS);
void GUIPen(TCanvas *pCanvas, TColor col, int width, int FS);
void GUIInit(int FS);
void GUIWind(double x1, double x2, double y1, double y2, int FS);
void GUIFin(int FS);

