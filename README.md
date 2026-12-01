# QEC-diary
I started learning QEC from "Quantum Error Correction: An Introductory Guide" [arXiv:1907.11157](https://arxiv.org/pdf/1907.11157). But just like typical publication papers, some of the equations are not fully derived. And some basic definitions are missing too.
I started with matrix form of $|0\rangle$ and $|1\rangle$. And then proofing basic maths, especially tensor product, that are frequently used. And the deriving the syndrome tables (table 1 & 2) using commutation relation trick. 
<!-- I also show relation between Hadamard gate and the polar basis. -->
![Description](Photos/20261107_181845.jpg)

![Description](Photos/20261107_181907.jpg)

![Description](Photos/20261107_181945.jpg)


A wild equation 19 appears! (And it generalizes into equation 29!) So I derived it with the help of ChatGPT and Claude. (Yes, I shamelessly admit it if it helps me learning faster and more efficient!) But after long chat from syndrome table, ChatGPT started to break down, probably it ran out of memory for freemium chat. It started to mess up with the ordering of tensor products. You can see the big scratches under the quantum circuit figure. So I turned into Claude.. and it gave clear mathematical structure, including the right expression of controlled $Z_1 Z_2$ gate which doesn't appear anywhere in any literature (at least I couldn't find it) but it deduced verbally from the concept of gate.
 <!-- So quantum circuit diagram is like Feynman diagram. They have their own "Feynman rules". In the Feyman diagram, you need to understand what interaction is to choose the right vertex. So does quantum gate, you need to know what it does to which qubit to pick the right "padding" for tensor product. -->
Plugging in each case of error into logical qubit, we can see which ancila survives for each error. I then noticed that <ins>syndrome s=0 if ancila $|0\rangle_A$ survives, and s=1 if  ancila $|1\rangle_A$ survives</ins>. So there must be a relation with the commutation relation trick before, and indeed, it was the shortcut!
![Description](Photos/20261107_182023.jpg)

<!-- ![Description](Photos/20261107_182101.jpg) -->

![Description](Photos/20261130_200341.jpg)