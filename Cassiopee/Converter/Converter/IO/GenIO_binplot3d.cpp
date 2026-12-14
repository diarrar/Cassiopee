/*    
    Copyright 2013-2026 ONERA.

    This file is part of Cassiopee.

    Cassiopee is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Cassiopee is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Cassiopee.  If not, see <http://www.gnu.org/licenses/>.
*/
// nasa plot3d binary file support

# include "Array/Array.h"
# include "GenIO.h"
# include <stdio.h>
# include <string.h>

using namespace K_ARRAY;
using namespace K_FLD;
using namespace std;

// Read n reals of realLength bytes (4 or 8) from the file into an E_Float
// array. The bytes are swapped in the type of the file (convertEndian), then
// the values are converted to E_Float.
// Return false if the file ends before the n values.
static E_Bool readReals(FILE* ptrFile, E_Float* dst, E_Int n, E_Int realLength,
                        E_Bool convertEndian)
{
  E_Bool ok;
  if (realLength == 8)
  {
    double* buf = new double [n];
    ok = ((E_Int)fread(buf, sizeof(double), n, ptrFile) == n);
    if (convertEndian == true)
      for (E_Int i = 0; i < n; i++) dst[i] = (E_Float)DBE(buf[i]);
    else
      for (E_Int i = 0; i < n; i++) dst[i] = (E_Float)buf[i];
    delete [] buf;
  }
  else
  {
    float* buf = new float [n];
    ok = ((E_Int)fread(buf, sizeof(float), n, ptrFile) == n);
    if (convertEndian == true)
      for (E_Int i = 0; i < n; i++) dst[i] = (E_Float)FBE(buf[i]);
    else
      for (E_Int i = 0; i < n; i++) dst[i] = (E_Float)buf[i];
    delete [] buf;
  }
  return ok;
}

// Read n integers of intLength bytes (4 or 8) from the file into an E_Float
// array (iblank stored as cellN). Return false if the file ends before.
static E_Bool readIntsAsReals(FILE* ptrFile, E_Float* dst, E_Int n,
                              E_Int intLength, E_Bool convertEndian)
{
  E_Bool ok;
  if (intLength == 8)
  {
    E_LONG* buf = new E_LONG [n];
    ok = ((E_Int)fread(buf, sizeof(E_LONG), n, ptrFile) == n);
    if (convertEndian == true)
      for (E_Int i = 0; i < n; i++) dst[i] = (E_Float)LBE(buf[i]);
    else
      for (E_Int i = 0; i < n; i++) dst[i] = (E_Float)buf[i];
    delete [] buf;
  }
  else
  {
    int* buf = new int [n];
    ok = ((E_Int)fread(buf, sizeof(int), n, ptrFile) == n);
    if (convertEndian == true)
      for (E_Int i = 0; i < n; i++) dst[i] = (E_Float)IBE(buf[i]);
    else
      for (E_Int i = 0; i < n; i++) dst[i] = (E_Float)buf[i];
    delete [] buf;
  }
  return ok;
}

// Close the file and return the error code of the readers
static E_Int readError(FILE* ptrFile, const char* reader, const char* file,
                       const char* msg)
{
  printf("Warning: %s: %s: %s.\n", reader, file, msg);
  fclose(ptrFile);
  return 1;
}

//=============================================================================
/* 
   Find xyz, q, and f file name if they exists in file.
   Its the caller responsability to free the returned char*.
   IN: file: file to be opened
   OUT: xyzFile, qFile, fFile: real file name that can be opened
   Retourne le nombre de fichiers que l'on peut ouvrir (0,1,2 ou 3).
   
   Regle:
   Si le fichier file existe, on determine si c'est un xyz, q ou f file
   suivant l'extension:
   - .gbin: xyz
   - .qbin: q
   - .fbin: f
   Sinon, on compose un nom file + .gbin, file + .qbin, file + .fbin, et
   on regarde si ces fichiers existent.
*/
//=============================================================================
E_Int K_IO::GenIO::findOpenablePlot3dFiles(
  char* file,
  char*& xyzFile, char*& qFile, char*& fFile)
{
  FILE* ptrFile;
  xyzFile = NULL; qFile = NULL; fFile = NULL;
  char temp[120];
  E_Bool used;
  
  E_Int openable = 0;
  
  // Analyse la chaine file, decoupe suivant les virgules
  char split[3][120];
  E_Int c = 0;
  E_Int n = 0;
  E_Int l = 0;
  while (file[c] != '\0')
  {
    split[n][l] = file[c];
    if (file[c] == ',') // multiple files in string
    {
      split[n][l] = '\0';
      n++;
      if (n >= 4)
      {
        printf("Warning: too many file names provided. Only 3 are taken into account.\n");
        n--;
        break;
      }
      l = 0;
    }
    else
      l++;
    c++;
  }
  split[n][l] = '\0';
  
  // Examine chaque nom de fichier, existe-t-il?
  for (E_Int i = 0; i <= n; i++)
  {
    used = false;
    l = strlen(split[i]);
    
    ptrFile = fopen(split[i], "rb");

    // Le fichier peut-etre ouvert
    if (ptrFile != NULL)
    {
      used = true;
      if (l >= 4)
      {
        temp[0] = split[i][l-4]; temp[1] = split[i][l-3];  
        temp[2] = split[i][l-2]; temp[3] = split[i][l-1];
        temp[4] = '\0';
        if (strcmp(temp, "gbin") == 0)
        {
          if (xyzFile == NULL)
          {
            xyzFile = new char[120];
            openable++;
          }
          else
            printf("Warning: multiple file names given for xyz definition. Discarding previous one.\n");
          strcpy(xyzFile, split[i]);
        }
        else if (strcmp(temp, "qbin") == 0)
        {
          if (qFile == NULL)
          {
            qFile = new char[120];
            openable++;
          }
          else
            printf("Warning: multiple file names given for q definition. Discarding previous one.\n");
          strcpy(qFile, split[i]);
        }
        else if (strcmp(temp, "fbin") == 0)
        {
          if (fFile == NULL)
          {
            fFile = new char[120];
            openable++;
          }
          else
            printf("Warning: multiple file names given for f definition. Discarding previous one.\n");
          strcpy(fFile, split[i]);
        }
        else
        {
          printf("Warning: findOpenablePlot3dFiles: assuming that file is an xyz plot 3d file.\n");
          xyzFile = new char[120];
          openable++;
          strcpy(xyzFile, split[i]);
        }
      }
      else
      {
        printf("Warning: findOpenablePlot3dFiles: assuming that file is an xyz  plot 3d file.\n");
        xyzFile = new char[120];
        openable++;
        strcpy(xyzFile, split[i]);
      }
      fclose(ptrFile);
    }
    else
    {
      // Le nom n'existe pas. On verifie s'il s'agit d'un nom generique
      strcpy(temp, split[i]);
      strcat(temp, ".gbin");
      ptrFile = fopen(temp, "rb");
      
      if (ptrFile != NULL)
      {
        used = true;
        xyzFile = new char[120];
        openable++;
        strcpy(xyzFile, temp);
        fclose(ptrFile);
      }
      
      strcpy(temp, split[i]);
      strcat(temp, ".qbin");
      ptrFile = fopen(temp, "rb");
      
      if (ptrFile != NULL)
      {
        used = true;
        qFile = new char[120];
        openable++;
        strcpy(qFile, temp);
        fclose(ptrFile);
      }
      
      strcpy(temp, split[i]);
      strcat(temp, ".fbin");
      ptrFile = fopen(temp, "rb");
      
      if (ptrFile != NULL)
      {
        used = true;
        fFile = new char[120];
        openable++;
        strcpy(fFile, temp);
        fclose(ptrFile);
      }
    }
    if (used == false)
      printf("Warning: findOpenablePlot3dFiles: the name %s in file string can not be used.\n", split[i]);
  } // pour chaque nom splitte
  
  return openable;
}

//=============================================================================
// Trouve les noms reels de fichiers a ecrire.
// IN: file: nom du fichier
// IN: varString: chaine des variables
// OUT: xyzFile, qFile, fFile: nom des fichiers reels a ecrire.
//=============================================================================
E_Int K_IO::GenIO::findWritablePlot3dFiles(
  char* file,
  char* varString,
  char*& xyzFile, char*& qFile, char*& fFile)
{
  char temp[120];
  E_Int writable = 0;

  // Analyse la chaine file, decoupe suivant les virgules
  char split[3][120];
  E_Int c = 0;
  E_Int n = 0;
  E_Int l = 0;
  while (file[c] != '\0')
  {
    split[n][l] = file[c];
    if (file[c] == ',') // multiple files in string
    {
      split[n][l] = '\0';
      n++;
      if (n >= 4)
      {
        printf("Warning: you have provided too much file names. Only 3 are taken into account.\n");
        n--;
        break;
      }
      l = 0;
    }
    else
      l++;
    c++;
  }
  split[n][l] = '\0';
  
  E_Int resx = isCoordinateXPresent(varString);
  E_Int resy = isCoordinateYPresent(varString);
  E_Int resz = isCoordinateZPresent(varString);
  //E_Int rescelln = isNamePresent("cellN", varString);
  //if (rescelln == -1) rescelln = isNamePresent("cellnf", varString);
  E_Int resro = isDensityPresent(varString);
  E_Int resrou = isMomentumXPresent(varString);
  E_Int resrov = isMomentumYPresent(varString);
  E_Int resrow = isMomentumZPresent(varString);
  E_Int resroE = isEnergyStagnationDensityPresent(varString);

  // Examine le nom du fichier
  for (E_Int i = 0; i <= n; i++)
  {
    // xyz files
    if (resx != -1 && resy != -1 && resz != -1)
    {
      l = strlen(split[i]);
      if (l >= 4)
      {
        temp[0] = split[i][l-4]; temp[1] = split[i][l-3];  
        temp[2] = split[i][l-2]; temp[3] = split[i][l-1];
        temp[4] = '\0';
        if (strcmp(temp, "gbin") == 0)
        {
          if (xyzFile == NULL)
          {
            xyzFile = new char[120];
            writable++;
          }
          else
            printf("Warning: you gave multiple file names for xyz definition. Discarding previous one.\n");
          strcpy(xyzFile, split[i]);
        }
      }
    }

    // q file
    if (resro != -1 && resrou != -1 && resrov != -1 &&
        resrow != -1 && resroE != -1 )
    {
      l = strlen(split[i]);
      if (l >= 4)
      {
        temp[0] = split[i][l-4]; temp[1] = split[i][l-3];  
        temp[2] = split[i][l-2]; temp[3] = split[i][l-1];
        temp[4] = '\0';
        if (strcmp(temp, "qbin") == 0)
        {
          if (qFile == NULL)
          {
            qFile = new char[120];
            writable++;
          }
          else
            printf("Warning: you gave multiple file names for q definition. Discarding previous one.\n");
          strcpy(qFile, split[i]);
        }
      }
    }
    
    // f file
    l = strlen(split[i]);
    if (l >= 4)
    {
      temp[0] = split[i][l-4]; temp[1] = split[i][l-3];  
      temp[2] = split[i][l-2]; temp[3] = split[i][l-1];
      temp[4] = '\0';
      if (strcmp(temp, "fbin") == 0)
      {
        if (fFile == NULL)
        {
          fFile = new char[120];
          writable++;
        }
        else
          printf("Warning: you gave multiple file names for f definition. Discarding previous one.\n");
        strcpy(fFile, split[i]);
      }
    }
  } // pour chaque nom splitte
  
  // Examine le nom du fichier
  for (E_Int i = 0; i <= n; i++)
  {
    if (xyzFile == NULL && resx != -1 && resy != -1 && resz != -1)
    {
      // nom generique
      xyzFile = new char[120];
      strcpy(xyzFile, split[i]);
      strcat(xyzFile, ".gbin");
      writable++;
    }
    
    if (qFile == NULL && resro != -1 && resrou != -1 && resrov != -1 &&
        resrow != -1 && resroE != -1 )
    {
      qFile = new char[120];
      writable++;
      strcpy(qFile, split[i]);
      strcat(qFile, ".qbin");
    }

    if (fFile == NULL)
    {
      fFile = new char[120];
      writable++;
      strcpy(fFile, split[i]);
      strcat(fFile, ".fbin");
    }
  }
  
  return writable;
}

//=============================================================================
/* 
   Read xyz file.
 */
//=============================================================================
E_Int K_IO::GenIO::xyzread(
  char* file, char*& varString,
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& field)
{
  FILE* ptrFile;
  E_Int s;
  
  /* Constants */
  E_Int si = sizeof(int);
  E_Int si2 = sizeof(E_LONG);
  
  // Check endianess
  E_Int ret = v3dCheckEndian(file); // similar to v3d
  if (ret == -1)
  {
    printf("Warning: xyzread: can not open file %s.\n", file);
    return 1;
  }
  if (ret == -2)
  {
    printf("Warning: xyzread: format in file %s is not recognised.\n", file);
    return 1;
  }
  else if (ret == 0)
  {
    _convertEndian = false;
    _intLength = 4;
  }
  else if (ret == 1)
  {
    _convertEndian = false;
    _intLength = 8;
  }
  else if (ret == 2)
  {
    _convertEndian = true;
    _intLength = 4;
  }
  else
  {
    _convertEndian = true;
    _intLength = 8;
  }

  /* Opening */
  ptrFile = fopen(file, "rb");
  if (ptrFile == NULL)
  {
    printf("Warning: xyzread: can not open file %s.\n", file);
    return 1;
  }
  const char* R = "xyzread";

  // Read number of zones in file
  E_Int nzones;
  if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep : taille int
      readInt(nzones, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
      readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep : taille int
      s != _intLength || nzones <= 0)
    return readError(ptrFile, R, file, "invalid number of zones");

  if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 ||
      s != _intLength*3*nzones) // sep : nombre de zones * 3 * taille int
    return readError(ptrFile, R, file, "invalid zone dimension record");

  // Read dimensions of zones
  for (E_Int i = 0; i < nzones; i++)
  {
    E_Int ip, jp, kp;
    if (readInt(ip, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        readInt(jp, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        readInt(kp, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        ip <= 0 || jp <= 0 || kp <= 0)
      return readError(ptrFile, R, file, "invalid zone dimensions");

    ni.push_back(ip);
    nj.push_back(jp);
    nk.push_back(kp);
  }

  E_Int iblank = false;

  // Sep
  if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep : nombre de zone * taille int * 3
      s != _intLength*3*nzones)
    return readError(ptrFile, R, file, "invalid zone dimension record");

  // Read x,y,z coordinates
  for (E_Int i = 0; i < nzones; i++)
  {
    E_Int np = ni[i]*nj[i]*nk[i];
    if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1) // sep taille dom * 3 * taille float
      return readError(ptrFile, R, file, "file ends before the coordinates");

    if (s == np*(3*8+_intLength))
    {
      _realLength = 8;
      iblank = true;
    }
    else if (s == np*(3*4+_intLength))
    {
      _realLength = 4;
      iblank = true;
    }
    else if (s == np*3*8)
    {
      _realLength = 8;
      iblank = false;
    }
    else if (s == np*3*4)
    {
      _realLength = 4;
      iblank = false;
    }
    else
      return readError(ptrFile, R, file, "invalid coordinate record");
    if (i > 0 && iblank != (field[0]->getNfld() == 4))
      return readError(ptrFile, R, file, "iblank present in some zones only");
    E_Int sep = s;

    FldArrayF* f = NULL;
    E_Bool ok;
    if (iblank == true)
    {
      f = new FldArrayF(np, 4);
      ok = readReals(ptrFile, f->begin(), 3*np, _realLength, _convertEndian) &&
        readIntsAsReals(ptrFile, f->begin(4), np, _intLength, _convertEndian);
    }
    else
    {
      f = new FldArrayF(np, 3);
      ok = readReals(ptrFile, f->begin(), 3*np, _realLength, _convertEndian);
    }
    field.push_back(f);

    if (ok == false || readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep taille dom *3 ou *4 taille float
        s != sep)
      return readError(ptrFile, R, file, "truncated or invalid coordinate record");
  }

  fclose(ptrFile);

  // Build varString
  if (iblank == true)
    strcpy(varString, "x,y,z,cellN");
  else
    strcpy(varString, "x,y,z");
  return 0;
}

//=============================================================================
/* Read q file. */
//=============================================================================
E_Int K_IO::GenIO::p3dqread(
  char* file, char*& varString,
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& field)
{
  FILE* ptrFile;
  E_Int s;
  
  E_Int xyzdone = false;
  if (ni.size() != 0) xyzdone = true;

  /* Constants */
  E_Int si = sizeof(int);
  E_Int si2 = sizeof(E_LONG);
  
  // Check endianess
  E_Int ret = v3dCheckEndian(file); // similar to v3d
  if (ret == -1)
  {
    printf("Warning: qread: can not open file %s.\n", file);
    return 1;
  }
  if (ret == -2)
  {
    printf("Warning: qread: format in file %s is not recognised.\n", file);
    return 1;
  }
  else if (ret == 0)
  {
    _convertEndian = false;
    _intLength = 4;
  }
  else if (ret == 1)
  {
    _convertEndian = false;
    _intLength = 8;
  }
  else if (ret == 2)
  {
    _convertEndian = true;
    _intLength = 4;
  }
  else
  {
    _convertEndian = true;
    _intLength = 8;
  }

  /* Opening */
  ptrFile = fopen(file, "rb");
  if (ptrFile == NULL)
  {
    printf("Warning: qread: can not open file %s.\n", file);
    return 1;
  }
  const char* R = "qread";

  // Read number of zones in file
  E_Int nzones;
  if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep
      readInt(nzones, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
      readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep : taille int
      s != _intLength || nzones <= 0)
    return readError(ptrFile, R, file, "invalid number of zones");

  // Coherence
  if (xyzdone == true && (E_Int)ni.size() != nzones)
    return readError(ptrFile, R, file, "the number of zones in q and xyz files is different");

  if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 ||
      s != _intLength*3*nzones) // sep : nombre de zones * 3 * taille int
    return readError(ptrFile, R, file, "invalid zone dimension record");

  // Read dimensions of zones
  for (E_Int i = 0; i < nzones; i++)
  {
    E_Int ip, jp, kp;
    if (readInt(ip, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        readInt(jp, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        readInt(kp, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        ip <= 0 || jp <= 0 || kp <= 0)
      return readError(ptrFile, R, file, "invalid zone dimensions");

    // Coherence
    if (xyzdone == true)
    {
      if (ip != ni[i] || jp != nj[i] || kp != nk[i])
        return readError(ptrFile, R, file, "zones in q file and xyz are different");
    }
    else
    {
      ni.push_back(ip);
      nj.push_back(jp);
      nk.push_back(kp);
    }
  }

  // Sep
  if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 ||
      s != _intLength*3*nzones) // sep : nombre de zones * 3 * taille int
    return readError(ptrFile, R, file, "invalid zone dimension record");

  // Read ro, rou, rov, row, roE
  for (E_Int i = 0; i < nzones; i++)
  {
    if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1)
      return readError(ptrFile, R, file, "file ends before the flow parameters");
    E_Int realLength = 0; // precision of the file, from the separator (4 reals)
    if (s == 4*8) realLength = 8;
    else if (s == 4*4) realLength = 4;
    else // sep 4 * taille float
      return readError(ptrFile, R, file, "invalid flow parameter record");

    char params[4*8]; // Mach, etc..
    if ((E_Int)fread(params, 1, 4*realLength, ptrFile) != 4*realLength ||
        readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 ||
        s != 4*realLength) // sep 4 * taille float
      return readError(ptrFile, R, file, "invalid flow parameter record");

    E_Int ip = ni[i];
    E_Int jp = nj[i];
    E_Int kp = nk[i];
    E_Int sizeBytes = 5*realLength*ip*jp*kp;
    if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 ||
        s != sizeBytes) // sep 5 * taille float * taille ndom
      return readError(ptrFile, R, file, "invalid conservative variable record");

    E_Int start = 1;
    if (xyzdone == false)
    {
      FldArrayF* f = new FldArrayF(ip*jp*kp, 5);
      field.push_back(f);
    }
    else
    {
      FldArrayF* f = field[i];
      E_Int size = f->getSize();
      E_Int nfld = f->getNfld();
      f->reAlloc(size, 5+nfld);
      start = nfld+1;
      if (nfld == 4)
      {
        // Deplacement de cellN a la fin, les variables prennent sa place
        E_Float* pf = f->begin();
        for (E_Int p = 0; p < size; p++)
          pf[8*size+p] = pf[3*size+p];
        start = nfld;
      }
    }
    if (readReals(ptrFile, field[i]->begin(start), 5*ip*jp*kp, realLength, _convertEndian) == false ||
        readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep taille dom * 5 * taille float
        s != sizeBytes)
      return readError(ptrFile, R, file, "truncated or invalid conservative variable record");
  }
  fclose(ptrFile);

  // Build varString
  if (xyzdone == false)
    strcpy(varString, "ro,rou,rov,row,roE");
  else
  {
    if (field[0]->getNfld() == 9)
    {
      strcpy(varString, "x,y,z,ro,rou,rov,row,roE,cellN");
    }
    else
      strcpy(varString, "x,y,z,ro,rou,rov,row,roE");
  }
  return 0;
}

//=============================================================================
E_Int K_IO::GenIO::p3dfread(
  char* file, char*& varString,
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& field)
{
  FILE* ptrFile;
  vector<E_Int> nvar;

  // Un fichier a deja ete lu
  E_Bool xyzdone = false;
  if (ni.size() != 0)
    xyzdone = true;

  // Le cellN a ete lu
  E_Bool cellN = false;
  if (xyzdone == true)
  {
    E_Int l = strlen(varString);
    if (l >= 5 && varString[l-5] == 'c' && varString[l-4] == 'e' &&
        varString[l-3] == 'l' && varString[l-2] == 'l' &&
        varString[l-1] == 'N')
      cellN = true;
  }
  
  /* Constants */
  E_Int si = sizeof(int);
  E_Int si2 = sizeof(E_LONG);
  
  // Check endianess
  E_Int ret = v3dCheckEndian(file); // similar to v3d
  if (ret == -1)
  {
    printf("Warning: fread: can not open file %s.\n", file);
    return 1;
  }
  if (ret == -2)
  {
    printf("Warning: fread: format in file %s is not recognised.\n", file);
    return 1;
  }
  else if (ret == 0)
  {
    _convertEndian = false;
    _intLength = 4;
  }
  else if (ret == 1)
  {
    _convertEndian = false;
    _intLength = 8;
  }
  else if (ret == 2)
  {
    _convertEndian = true;
    _intLength = 4;
  }
  else
  {
    _convertEndian = true;
    _intLength = 8;
  }

  /* Opening */
  ptrFile = fopen(file, "rb");
  if (ptrFile == NULL)
  {
    printf("Warning: fread: can not open file %s.\n", file);
    return 1;
  }
  const char* R = "fread";
  E_Int s;

  // Read number of zones in file
  E_Int nzones;
  if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep taille int
      readInt(nzones, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
      readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep taille int
      s != _intLength || nzones <= 0)
    return readError(ptrFile, R, file, "invalid number of zones");

  // Coherence
  if (xyzdone == true && (E_Int)ni.size() != nzones)
    return readError(ptrFile, R, file, "the number of zones in f and xyz or q files is different");

  if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 ||
      s != _intLength*4*nzones) // sep nombre de zones * 4 * taille int
    return readError(ptrFile, R, file, "invalid zone dimension record");

  // Read dimensions and number of variables of zones
  for (E_Int i = 0; i < nzones; i++)
  {
    E_Int ip, jp, kp, nv;
    if (readInt(ip, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        readInt(jp, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        readInt(kp, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        readInt(nv, _intLength, ptrFile, _convertEndian, si, si2) != 1 ||
        ip <= 0 || jp <= 0 || kp <= 0 || nv <= 0)
      return readError(ptrFile, R, file, "invalid zone dimensions");
    // the variables are named after the first zone
    if (i > 0 && nv != nvar[0])
      return readError(ptrFile, R, file, "the number of variables differs between zones");
    nvar.push_back(nv);

    // Coherence
    if (xyzdone == true)
    {
      if (ip != ni[i] || jp != nj[i] || kp != nk[i])
        return readError(ptrFile, R, file, "zones in f file and xyz or q files are different");
    }
    else
    {
      ni.push_back(ip); nj.push_back(jp); nk.push_back(kp);
    }
  }

  // Sep
  if (readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 ||
      s != _intLength*4*nzones) // sep nombre de zone * taille int * 4
    return readError(ptrFile, R, file, "invalid zone dimension record");

  // Read additional variables
  for (E_Int i = 0; i < nzones; i++)
  {
    E_Int sep;
    if (readInt(sep, si, ptrFile, _convertEndian, si, si2) != 1) // sep taille dom * nvar * taille float
      return readError(ptrFile, R, file, "file ends before the variables");

    E_Int ip = ni[i];
    E_Int jp = nj[i];
    E_Int kp = nk[i];
    E_Int nv = nvar[i];
    // precision of the file from the size of the data block (4 or 8 bytes per real)
    E_Int realLength;
    if (sep == 8*nv*ip*jp*kp) realLength = 8;
    else if (sep == 4*nv*ip*jp*kp) realLength = 4;
    else
      return readError(ptrFile, R, file, "invalid variable record");
    E_Int start = 1;
    if (xyzdone == false)
    {
      FldArrayF* f = new FldArrayF(ip*jp*kp, nv);
      field.push_back(f);
    }
    else
    {
      FldArrayF* f = field[i];
      E_Int size = f->getSize();
      E_Int nfld = f->getNfld();
      f->reAlloc(size, nv+nfld);
      start = nfld+1;
      if (cellN == true)
      {
        // Deplacement de cellN a la fin, les variables prennent sa place
        E_Float* pf = f->begin();
        for (E_Int p = 0; p < size; p++)
          pf[(nfld+nv-1)*size+p] = pf[(nfld-1)*size+p];
        start = nfld;
      }
    }
    if (readReals(ptrFile, field[i]->begin(start), nv*ip*jp*kp, realLength, _convertEndian) == false ||
        readInt(s, si, ptrFile, _convertEndian, si, si2) != 1 || // sep taille dom * nvar * taille float
        s != sep)
      return readError(ptrFile, R, file, "truncated or invalid variable record");
  }
  fclose(ptrFile);

  // Build varString
  char no[128];
  if (cellN == false)
  {
    E_Int nv = nvar[0];
    for (E_Int p = 0 ; p < nv; p++)
    {
      if (strlen(varString) != 0) strcat(varString, ",");
      strcat(varString, "var");
      sprintf(no, SF_D_, p);
      strcat(varString, no);
    }
  }
  else
  {
    E_Int nv = nvar[0];
    E_Int l = strlen(varString);
    varString[l-6] = '\0';
    for (E_Int p = 0 ; p < nv; p++)
    {
      if (strlen(varString) != 0)
        strcat(varString, ",");
      strcat(varString, "var");
      sprintf(no, SF_D_, p);
      strcat(varString, no);
    }
    strcat(varString, ",cellN");
  }

  return 0;
}

//=============================================================================
/* plot3dread.
   Read binary plot3d file as generated by ifort compiler. */
//=============================================================================
E_Int K_IO::GenIO::plot3dread(
  char* file, char*& varString,
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& field, vector<char*>& zoneNames)
{
  varString = new char [K_ARRAY::VARSTRINGLENGTH];
  varString[0] = '\0';

  // Find the openable files
  char* xyzFile = NULL;
  char* qFile = NULL;
  char* fFile = NULL;
  E_Int res = findOpenablePlot3dFiles(file, xyzFile, qFile, fFile);
  
  if (res == 0)
  {
    return 1; // no openable file
  }

  // Read xyzFile if possible
  res = 0;
  if (xyzFile != NULL)
  {
    res = xyzread(xyzFile, varString, ni, nj, nk,
                  field);
    delete [] xyzFile;
  }

  // Cree les noms de zones
  E_Int fieldSize = field.size();
  for (E_Int i = 0; i < fieldSize; i++)
  {
    char* zoneName = new char [128];
    sprintf(zoneName, "Zone" SF_D_, i);
    zoneNames.push_back(zoneName);
  }

  // Read q file if possible (an error of a previous file stops the reading)
  if (qFile != NULL)
  {
    if (res == 0) res = p3dqread(qFile, varString, ni, nj, nk,
                                 field);
    delete [] qFile;
  }

  // Read f file if possible
  if (fFile != NULL)
  {
    if (res == 0) res = p3dfread(fFile, varString, ni, nj, nk,
                                 field);
    delete [] fFile;
  }

  // Byte order: values are converted on read, in the type of each file
  return res;
}

//=============================================================================
// xyzwrite
//=============================================================================
E_Int K_IO::GenIO::xyzwrite(
  char* file, char* varString, 
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& field, E_Int isize, E_Int rsize, 
  E_Bool convertEndian)
{
  FILE* ptrFile;
  E_Int res, resCellN;

  /* Constants */
  E_Int si = sizeof(int);
  E_Int si2 = sizeof(E_LONG);

  // Open file
  ptrFile = fopen(file, "wb");
  if (ptrFile == NULL)
  {
    printf("Warning: xyzwrite: can not open file %s\n.", file);
    return 1;
  }

  // Get number of variables
  if (field.size() == 0) return 0; // nothing to write
  E_Int nvar = field[0]->getNfld();

  // Sep: taille int
  writeInt(isize, si,
           ptrFile, convertEndian, si, si2);

  // Nombre de zones
  E_Int nzones = field.size();
  writeInt(nzones, isize,
           ptrFile, convertEndian, si, si2);

  // Sep: taille int
  writeInt(isize, si,
           ptrFile, convertEndian, si, si2);

  // Sep: nombre de zones * 3 * taille int
  writeInt(nzones * isize * 3, si,
           ptrFile, convertEndian, si, si2);

  for (E_Int i = 0; i < nzones; i++)
  { 
    writeInt(ni[i], isize,
             ptrFile, convertEndian, si, si2);
    writeInt(nj[i], isize,
             ptrFile, convertEndian, si, si2);
    writeInt(nk[i], isize,
             ptrFile, convertEndian, si, si2);
  }
  
  // Sep : nombre de zones * 3 * taille int
  writeInt(nzones * isize * 3, si,
           ptrFile, convertEndian, si, si2);

  resCellN = isNamePresent("cellN", varString);
  if (resCellN == -1) resCellN = isNamePresent("cellnf", varString);
  if (resCellN == -1) resCellN = isNamePresent("cellNF", varString);

  nvar = 3 * sizeof(E_Float);
  if (resCellN != -1)
    nvar = nvar + isize;

  for (E_Int i = 0; i < nzones; i++)
  {
    // Get buffer
    FldArrayF buf(*field[i]);
    if (convertEndian == true)
      convertEndianField(buf);

    // Sep: taille dom * nvar * taille float
    writeInt(ni[i]*nj[i]*nk[i] * nvar, si,
             ptrFile, convertEndian, si, si2);

    res = isCoordinateXPresent(varString);
    fwrite(buf.begin(res+1), sizeof(E_Float), 
           ni[i]*nj[i]*nk[i], ptrFile);
    res = isCoordinateYPresent(varString);
    fwrite(buf.begin(res+1), sizeof(E_Float), 
           ni[i]*nj[i]*nk[i], ptrFile);
    res = isCoordinateZPresent(varString);
    fwrite(buf.begin(res+1), sizeof(E_Float), 
           ni[i]*nj[i]*nk[i], ptrFile);
    
    if (resCellN != -1)
    {
      // iblank from the unswapped cellN, then swapped as an integer
      E_Float* pf = field[i]->begin(resCellN+1);
      if (isize == si)
      {
        int* iblank = new int[ni[i]*nj[i]*nk[i]];
        if (convertEndian == true)
        {
          for (E_Int ind = 0; ind < ni[i]*nj[i]*nk[i]; ind++)
          {
            iblank[ind] = (int)pf[ind];
            iblank[ind] = IBE(iblank[ind]);
          }
        }
        else
        {
          for (E_Int ind = 0; ind < ni[i]*nj[i]*nk[i]; ind++)
          {
            iblank[ind] = (int)pf[ind];
          }
        }
        fwrite(iblank, isize, ni[i]*nj[i]*nk[i], ptrFile);
        delete [] iblank;
      }
      else
      {
        E_LONG* iblank = new E_LONG[ni[i]*nj[i]*nk[i]];
        if (convertEndian == true)
        {
          for (E_Int ind = 0; ind < ni[i]*nj[i]*nk[i]; ind++)
          {
            iblank[ind] = (E_LONG)pf[ind];
            iblank[ind] = LBE(iblank[ind]);
          }
        }
        else
        {
          for (E_Int ind = 0; ind < ni[i]*nj[i]*nk[i]; ind++)
          {
            iblank[ind] = (E_LONG)pf[ind];
          }
        }
        fwrite(iblank, isize, ni[i]*nj[i]*nk[i], ptrFile);
        delete [] iblank;
      }
    }

    // Sep: taille dom * nvar * taille float
    writeInt(ni[i]*nj[i]*nk[i] * nvar, si,
             ptrFile, convertEndian, si, si2);
  }

  fclose(ptrFile);
  return 0;  
}

//=============================================================================
// qwrite
//=============================================================================
E_Int K_IO::GenIO::qwrite(
  char* file, char* varString, 
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& field, E_Int isize, E_Int rsize, 
  E_Bool convertEndian)
{
  FILE* ptrFile;
  E_Int res;

  /* Constants */
  E_Int si = sizeof(int);
  E_Int si2 = sizeof(E_LONG);

  // Open file
  ptrFile = fopen(file, "wb");
  if (ptrFile == NULL)
  {
    printf("Warning: qwrite: can not open file %s\n.", file);
    return 1;
  }

  // Get number of variables
  if (field.size() == 0) return 0; // nothing to write
  E_Int nvar = field[0]->getNfld();

  // Sep: taille int
  writeInt(isize, si, ptrFile, convertEndian, si, si2);

  // Nombre de zones
  E_Int nzones = field.size();
  writeInt(nzones, isize,
           ptrFile, convertEndian, si, si2);

  // Sep: taille int
  writeInt(isize, si,
           ptrFile, convertEndian, si, si2);

  // Sep: nombre de zones * 3 * taille int
  writeInt(nzones * isize * 3, si,
           ptrFile, convertEndian, si, si2);

  for (E_Int i = 0; i < nzones; i++)
  { 
    writeInt(ni[i], isize,
             ptrFile, convertEndian, si, si2);
    writeInt(nj[i], isize,
             ptrFile, convertEndian, si, si2);
    writeInt(nk[i], isize,
             ptrFile, convertEndian, si, si2);
  }
  
  // Sep: nombre de zones * 3 * taille int
  writeInt(nzones*isize*3, si,
           ptrFile, convertEndian, si, si2);

  nvar = 5;

  for (E_Int i = 0; i < nzones; i++)
  {
    // Get buffer
    FldArrayF buf(*field[i]);
    if (convertEndian == true) convertEndianField(buf);
    
    // Sep : 4 * taille double
    writeInt(4 * sizeof(E_Float), si,
             ptrFile, convertEndian, si, si2);

    // Mach,...
    E_Float value = 0.;
    fwrite(&value, sizeof(E_Float), 1, ptrFile);
    fwrite(&value, sizeof(E_Float), 1, ptrFile);
    fwrite(&value, sizeof(E_Float), 1, ptrFile);
    fwrite(&value, sizeof(E_Float), 1, ptrFile);

    // Sep : 4 * taille double
    writeInt(4 * sizeof(E_Float), si,
             ptrFile, convertEndian, si, si2);

    // Sep : taille dom * 5 * taille float
    writeInt(ni[i]*nj[i]*nk[i] * sizeof(E_Float) * nvar, si,
             ptrFile, convertEndian, si, si2);

    res = isDensityPresent(varString);
    fwrite(buf.begin(res+1), sizeof(E_Float), 
           ni[i]*nj[i]*nk[i], ptrFile);
    res = isMomentumXPresent(varString);
    fwrite(buf.begin(res+1), sizeof(E_Float), 
           ni[i]*nj[i]*nk[i], ptrFile);
    res = isMomentumYPresent(varString);
    fwrite(buf.begin(res+1), sizeof(E_Float), 
           ni[i]*nj[i]*nk[i], ptrFile);
    res = isMomentumZPresent(varString);
    fwrite(buf.begin(res+1), sizeof(E_Float), 
           ni[i]*nj[i]*nk[i], ptrFile); 
    res = isEnergyStagnationDensityPresent(varString);
    fwrite(buf.begin(res+1), sizeof(E_Float), 
           ni[i]*nj[i]*nk[i], ptrFile);

    // Sep : taille dom * nvar * taille float
    writeInt(ni[i]*nj[i]*nk[i] * sizeof(E_Float) * nvar, si,
             ptrFile, convertEndian, si, si2);
  }

  fclose(ptrFile);
  return 0;
}

//=============================================================================
// fwrite
// Ecrit les autres champs (autre que x,y,z)
// Si writeConservative=True, ecrit aussi les variables conservatives
//=============================================================================
E_Int K_IO::GenIO::ffwrite(
  char* file, char* varString, 
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& field, E_Int isize, E_Int rsize, 
  E_Bool convertEndian, E_Bool writeConservative)
{
  FILE* ptrFile;

  /* Constants */
  E_Int si = sizeof(int);
  E_Int si2 = sizeof(E_LONG);

  // Get number of variables
  if (field.size() == 0) return 0; // nothing to write
  E_Int nvar = field[0]->getNfld();

  // Open file
  ptrFile = fopen(file, "wb");
  if (ptrFile == NULL)
  {
    printf("Warning: ffwrite: can not open file %s\n.", file);
    return 1;
  }

  // Sep : taille int
  writeInt(isize, si,
           ptrFile, convertEndian, si, si2);

  // Nombre de zones
  E_Int nzones = field.size();
  writeInt(nzones, isize,
           ptrFile, convertEndian, si, si2);

  // Sep : taille int
  writeInt(isize, si,
           ptrFile, convertEndian, si, si2);

  // Position des variables
  E_Int resx = isCoordinateXPresent(varString);
  E_Int resy = isCoordinateYPresent(varString);
  E_Int resz = isCoordinateZPresent(varString);
  E_Int res1 = isDensityPresent(varString);
  E_Int res2 = isMomentumXPresent(varString);
  E_Int res3 = isMomentumYPresent(varString);
  E_Int res4 = isMomentumZPresent(varString);
  E_Int res5 = isEnergyStagnationDensityPresent(varString);

  // Variables written in the function file: all but the coordinates
  // (and the conservative variables if they are written in the q file)
  vector<E_Int> nvw(nzones);
  for (E_Int i = 0; i < nzones; i++)
  {
    nvar = field[i]->getNfld();
    E_Int c = 0;
    for (E_Int nv = 1; nv <= nvar; nv++)
    {
      if (nv == resx+1 || nv == resy+1 || nv == resz+1) continue;
      if (writeConservative == false && 
          (nv == res1+1 || nv == res2+1 || nv == res3+1 ||
           nv == res4+1 || nv == res5+1)) continue;
      c++;
    }
    nvw[i] = c;
  }

  // Sep : nombre de zones * 4 * taille int
  writeInt(nzones * isize * 4, si,
           ptrFile, convertEndian, si, si2);

  for (E_Int i = 0; i < nzones; i++)
  { 
    writeInt(ni[i], isize,
             ptrFile, convertEndian, si, si2);
    writeInt(nj[i], isize,
             ptrFile, convertEndian, si, si2);
    writeInt(nk[i], isize,
             ptrFile, convertEndian, si, si2);
    writeInt(nvw[i], isize,
             ptrFile, convertEndian, si, si2);
  }
  
  // Sep : nombre de zones * 4 * taille int
  writeInt(nzones * isize * 4, si,
           ptrFile, convertEndian, si, si2);

  for (E_Int i = 0; i < nzones; i++)
  {
    nvar = field[i]->getNfld();

    // Get buffer
    FldArrayF buf(*field[i]);
    if (convertEndian == true) convertEndianField(buf);

    // Sep : taille dom * nvar ecrites * taille float
    writeInt(ni[i]*nj[i]*nk[i] * sizeof(E_Float) * nvw[i], si,
             ptrFile, convertEndian, si, si2);

    for (E_Int nv = 1; nv <= nvar; nv++)
    {
      if (nv == resx+1 || nv == resy+1 || nv == resz+1) continue;
      if (writeConservative == false && 
          (nv == res1+1 || nv == res2+1 || nv == res3+1 ||
           nv == res4+1 || nv == res5+1)) continue;
      fwrite(buf.begin(nv), sizeof(E_Float), 
             ni[i]*nj[i]*nk[i], ptrFile);
    }

    // Sep : taille dom * nvar ecrites * taille float
    writeInt(ni[i]*nj[i]*nk[i] * sizeof(E_Float) * nvw[i], si,
             ptrFile, convertEndian, si, si2);
  }

  fclose(ptrFile);
  return 0;  
}

//=============================================================================
// plot3dwrite
// write plot3d file, with options
// Return 1 upon failure.
//=============================================================================
E_Int K_IO::GenIO::plot3dwrite(
  char* file, char* dataFmt, char* varString, 
  vector<E_Int>& ni, vector<E_Int>& nj, vector<E_Int>& nk,
  vector<FldArrayF*>& field,
  vector<char*>& zoneNames, E_Int isize, E_Int rsize, 
  E_Bool convertEndian)
{
  // Find writable files
  char* xyzFile = NULL;
  char* qFile = NULL;
  char* fFile = NULL;
  findWritablePlot3dFiles(file, varString,
                          xyzFile, qFile, fFile);

  if (xyzFile != NULL)
  {
    E_Int resx = isCoordinateXPresent(varString);
    E_Int resy = isCoordinateYPresent(varString);
    E_Int resz = isCoordinateZPresent(varString);
    if (resx == -1 || resy == -1 || resz == -1)
    {
      if (resx == -1)
        printf("Warning: xyz can not be written because no x variable was found in array.\n");
      if (resy == -1)
        printf("Warning: xyz can not be written because no y variable was found in array.\n");
      if (resz == -1)
        printf("Warning: xyz can not be written because no z variable was found in array.\n");
    }
    else
    {
      xyzwrite(xyzFile, varString,
               ni, nj, nk, field, isize, rsize, convertEndian);
    }
    delete [] xyzFile;
  }

  if (qFile != NULL)
  {
    E_Int resro = isDensityPresent(varString);
    E_Int resrou = isMomentumXPresent(varString);
    E_Int resrov = isMomentumYPresent(varString);
    E_Int resrow = isMomentumZPresent(varString);
    E_Int resroE = isEnergyStagnationDensityPresent(varString);
    if (resro == -1 || resrou == -1 || resrov == -1 
        || resrow == -1 || resroE == -1)
    {
      if (resro == -1)
        printf("Warning: q file can not be written because no ro variable was found in array.\n");
      if (resrou == -1)
        printf("Warning: q file can not be written because no rou variable was found in array.\n");
      if (resrov == -1)
        printf("Warning: q file can not be written because no rov variable was found in array.\n");
      if (resrow == -1)
        printf("Warning: q file can not be written because no row variable was found in array.\n");
      if (resroE == -1)
        printf("Warning: q file can not be written because no roE variable was found in array.\n");
    }
    else
    {
      qwrite(qFile, varString,
             ni, nj, nk, field, isize, rsize, convertEndian); 
    }
    delete [] qFile;
  }
 
  if (fFile != NULL)
  {
    // conservative variables go to the function file when there is no q file
    E_Bool writeConservative = false;
    if (qFile == NULL) writeConservative = true;
    ffwrite(fFile, varString,
            ni, nj, nk, field, isize, rsize, convertEndian, 
            writeConservative); 
    delete [] fFile;
  }

  return 0;

}
