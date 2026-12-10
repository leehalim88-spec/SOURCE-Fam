#include <vcl.h>
#include "plot.h"
#include "GUIPlot.h";


void GUIMove(TCanvas *pCanvas, double x, double y, int FS)
{
  pCanvas->MoveTo(x, y);

  if(FS) emmove(x, -y);
}


void GUIDraw(TCanvas *pCanvas, double x, double y, int FS)
{
  pCanvas->LineTo(x, y);
  if(FS) emdraw(x, -y);
}


void GUIWrite(TCanvas *pCanvas, double x, double y, String title, int FS)
{

  pCanvas->TextOut(x, y, title);

  if(FS)
  {
    char* text = new char[ title.Length() + 1 ];
    strcpy( text, title.c_str() );

    emtextp(x, -y, text);
/*
    double x1, x2, y1, y2, sx, sy, dx, dy, tx, ty;
    int ix, iy;

    x1 = GUISize(x1,  5);
    x2 = GUISize(x2,  6);
    y1 = GUISize(y1,  7);
    y2 = GUISize(y2,  8);

    sx = x2 - x1;
    sy = y2 - y1;

    dx = sx/81;
    dy = sy/41;

    if(dx == 0)
    {
      dx = 1;
    }

    if(dy == 0)
    {
      dy = 1;
    }

    tx = ( x - x1)/dx;
    ty = (-y - y1)/dy;

    ix = (int)tx;
    iy = (int)ty;

    if(ix < 1) ix =1;
    if(ix > 80) ix = 80;
    if(iy < 1) iy = 1;
    if(iy > 40) iy = 40;

    emtext(ix, iy, text);
*/
  }
}

double GUISize(double size, int ID)
{
  // ID means:
  // 1 = set lower x  = x1
  // 2 = set upper x  = x2
  // 3 = set lower y  = y1
  // 4 = set upper y  = y2
  // 5 = get lower x  = x1
  // 6 = get upper x  = x2
  // 7 = get lower y  = y1
  // 8 = get upper y  = y2

  static double x1;
  static double x2;
  static double y1;
  static double y2;

  double value;

  switch (ID)
  {
    case 1:
      x1    = size;
      value = x1;
      break;

    case 2:
      x2    = size;
      value = x2;
      break;

    case 3:
      y1    = size;
      value = y1;
      break;

    case 4:
      y2    = size;
      value = y2;
      break;

    case 5:
      value = x1;
      break;

    case 6:
      value = x2;
      break;

    case 7:
      value = y1;
      break;

    case 8:
      value = y2;
      break;

    default:
      value = x1;
      break;
  }

  return value;
}

int GUIFont(TCanvas *pCanvas, TColor Col, int Size, AnsiString Name, int FS)
{

    pCanvas->Font->Name = Name;
    pCanvas->Font->Color= Col;
    pCanvas->Font->Size = Size;

    if(FS)
    {
      int thick = 0;
      int PenCol;
      switch(Col)
      {
        case clBlack:
          PenCol = (thick) ? THICK_BLACK : BLACK;
          break;
        case clRed:
          PenCol = (thick) ? THICK_RED : RED;
          break;
        case clGreen:
          PenCol = (thick) ? THICK_GREEN : GREEN;
          break;
        case clBlue:
          PenCol = (thick) ? THICK_BLUE : BLUE;
          break;
        case clYellow:
          PenCol = (thick) ? THICK_YELLOW : YELLOW;
          break;
        case clPurple:
          PenCol = (thick) ? THICK_MAGENTA : MAGENTA;
          break;
        case clWhite:
          PenCol = (thick) ? THICK_WHITE : WHITE;
          break;
        case clFuchsia:
          PenCol = (thick) ? THICK_CYAN : CYAN;
          break;
        default:
          PenCol = (thick) ? THICK_BLACK : BLACK;
          break;
       }

     empen(PenCol);

     char *name;
     int len = Name.Length();
     name = new char[len+1];

     strcpy(name, Name.c_str() );

     emfont(Size, name);


    }

    return pCanvas->Font->Size;

}


int GUIFont(TCanvas *pCanvas, int Size, AnsiString Name, int FS)
{
    pCanvas->Font->Size = Size;

    if(FS)
    {
     char *name;
     int len = Name.Length();
     name = new char[len+1];

     strcpy(name, Name.c_str() );

     emfont(Size, name);


    }

    return pCanvas->Font->Size;

}

void GUIPen(TCanvas *pCanvas, TColor col, int width, int FS)
{
  int MCol;
  pCanvas->Pen->Color = col;
  pCanvas->Pen->Width = width;

  if(FS)
  {
    int thick = (width>1) ? 1: 0;
    int PenCol;
    switch(col)
    {
        case clBlack:
          PenCol = (thick) ? THICK_BLACK : BLACK;
          break;
        case clRed:
          PenCol = (thick) ? THICK_RED : RED;
          break;
        case clGreen:
          PenCol = (thick) ? THICK_GREEN : GREEN;
          break;
        case clBlue:
          PenCol = (thick) ? THICK_BLUE : BLUE;
          break;
        case clYellow:
          PenCol = (thick) ? THICK_YELLOW : YELLOW;
          break;
        case clPurple:
          PenCol = (thick) ? THICK_MAGENTA : MAGENTA;
          break;
        case clWhite:
          PenCol = (thick) ? THICK_WHITE : WHITE;
          break;
        case clFuchsia:
          PenCol = (thick) ? THICK_CYAN : CYAN;
          break;
        default:
          PenCol = (thick) ? THICK_BLACK : BLACK;
          break;
     }

     empen(PenCol);
  }

}

void GUIInit(int FS)
{

  if(FS)
  {
    int ivdu = 1;
    int ihpg = 0;
    int ieps = 0;

    double width, height;

    eminit (ivdu, ihpg, ieps, &width, &height);
  }

}

void GUIWind(double x1, double x2, double y1, double y2, int FS)
{

  if(FS)
  {
    emwind (x1, x2, -y1, -y2);
    GUISize(x1,  1);
    GUISize(x2,  2);
    GUISize(-y1, 3);
    GUISize(-y2, 4);
  }

}

void GUIFin(int FS)
{
  if(FS)  emfin ();
}


