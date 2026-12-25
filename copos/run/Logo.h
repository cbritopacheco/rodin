/*
 *          Copyright Oscar RUZ NUNES 2026.
 * Distributed under the Boost Software License, Version 1.0.
 *       (See accompanying file LICENSE or copy at
 *          https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Logo.h
 * @brief Symbol and letters of COPOS as pictures of a few pixels, for the terminal.
 *
 * Two pixels side by side and two rows of them make one character of the terminal, so a
 * pixel is twice as tall as it is wide. The drawings are doc/logo/simbolo-oscuro.svg and
 * the letters of doc/logo/logo.svg.
 */
#ifndef COPOS_RUN_LOGO_H
#define COPOS_RUN_LOGO_H

#include <array>
#include <string_view>

namespace Copos::Run::Logo
{
  // clang-format off
  /// @brief Heart: `#` is the atrium with its snowflake, and `o` the ventricle, where the
  /// blood turns and leaves.
  constexpr std::array<std::string_view, 30> Symbol{
    "                        oo     oooo     oo              ",
    "                      ooooo    oooo    oooo             ",
    "                        ooooooooooooooooooo             ",
    "         ######         ooooooooooooo oooo              ",
    "         ######        ooooooooo       ooooo            ",
    "         #######     oooooooooo    o     oooo           ",
    "         ########    ooooooooo   oooo     ooo           ",
    "       ############   ooooooo   ooooooooooooo           ",
    "       ############     ooooo   oooooooooooooo          ",
    "    ##  ##########  ##   oooo   ooooooooooooooo         ",
    "   ####  ## ## ##  ####   ooo   ooooooo oooooooo        ",
    "  ######    ##    ######   ooo   oooooo oooooooooo      ",
    " ########  ####  ########  ooo   oooooo  oooooooooo     ",
    " ####  ####    ####  ####  ooo   oooooo  ooooo oooo     ",
    "                           ooo   oooooo  oooooo oooo    ",
    " ####  ####    ####  ####  ooo    ooooo  oooooo  oooo   ",
    " ########  ####  ######## oooo   ooooo  ooooooo  oooo   ",
    "  ######    ##    ####### ooo    ooooo  ooooooo   oooo  ",
    "   ####  ## ## ##  ####  oooo    ooooo  ooooooo   oooo  ",
    "   ###  ##########  ###  oooo    ooooo  ooooooo   oooo  ",
    "    #  ############  ##  oooo    ooooo  ooooooo    oooo ",
    "        ############     oooo    ooooo  ooooooo    oooo ",
    "        ###              oooo     ooooo  oooooo    oooo ",
    "          ###########     oooo     ooooooooooo     oooo ",
    "            ###########    oooo     oooooooooo    ooooo ",
    "               ##########   oooo      oooooo      oooo  ",
    "                  #########  ooooo               ooooo  ",
    "                      #######   ooooo           ooooo   ",
    "                           #####  oooooooo  ooooooooo   ",
    "                                      ooooooooooooo     ",
  };

  /// @brief The name.
  constexpr std::array<std::string_view, 12> Letters{
    "     #######           ########       ###########          ########           #######   ",
    "   ###########       ############     #############      ############       ########### ",
    "  ####     ###      ####      ####    ###       ###     ####      ####     ####     ##  ",
    " ###               ###          ###   ###        ###   ###          ###    ###          ",
    "####              ####          ####  ###        ###  ####          ####   #####        ",
    "###               ###            ###  ###       ###   ###            ###    #########   ",
    "###               ###            ###  #############   ###            ###      ######### ",
    "####              ####          ####  ###########     ####          ####          ##### ",
    " ###               ###          ###   ###              ###          ###             ### ",
    "  ####     ###      ####      ####    ###               ####      ####      ##     #### ",
    "   ###########       ############     ###                ############      ###########  ",
    "     #######           ########       ###                  ########          #######    ",
  };
  // clang-format on
}

#endif
