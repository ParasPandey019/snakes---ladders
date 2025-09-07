This project implements a voice-controlled version of the classic Snake and Ladder game. The system recognizes player commands like "roll"  using Hidden Markov Models (HMM) for voice recognition. The game allows players to roll dice and move their pieces based on voice inputs, creating an interactive and engaging experience.

Features:


Voice Recognition:
	Recognizes specific voice commands: "roll" "
	Ignores unintended or untrained inputs.
Game Mechanics:
	Classic Snake and Ladder gameplay with player turns.
	Automatic dice rolls and position updates based on voice input.
Error Handling:
	Handles misrecognitions gracefully.
	Waits for valid input before proceeding.

************************************************************************************************

Instructions to run the project--------------------------------------


You need to first follow the requirement.txt file instructions to make all the setup done at your system.

*** Open the solution in visual studio 2010.
*** Run the project.
*** click the enter button and speak the word "roll".
*** If the spoken word is correct , then dice is rolled and the number that appears on the roll dice, that many times a piece will move
*** if you will speak word other than roll then it not recognized that word and the game will not proceed further until it recognized the word "roll".
*** in that way game will run and whichever player won it will show after the game finished.
 
