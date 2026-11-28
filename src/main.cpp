#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>

#include <iostream>

int main()
{
   SetConsoleOutputCP(CP_UTF8);
   std::cout << "чото" << std::endl;
   return 0;
}