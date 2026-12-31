Your own sprites for the hamsters of the makep menu
===================================================

Put a PNG here named after the companion and the menu draws it as it is, instead of the default
drawing:

    pipas.png     main menu
    canela.png    analysis, clustering, reference frame
    tofu.png      inputs, restraints, membrane
    turbo.png     pipeline
    llave.png     tools
    mirona.png    queues, QOS, memory
    bolita.png    the other menus
    dormido.png   on exit

- Transparent background. The empty margin is cropped and, if it is wider than 32 pixels, it is
  scaled down (each pixel is half a character high: a 32x32 sprite takes 32 columns and 16 lines).
- Plain PNG (RGB/RGBA, grey or palette). Nothing needs to be installed.
- Exact colours: put "export MAKEP_TRUECOLOR=1" in ~/.bashrc if your terminal has 24-bit colour
  (MobaXterm, Windows Terminal, iTerm2, most Linux terminals). Without it, the 256-colour palette is used.
- The PNGs of this folder are not uploaded to git (.gitignore): they stay only on the cluster.
