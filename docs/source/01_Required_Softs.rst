I. Install SLiM
================

1) Set Directories: 
----------------------------------

.. code-block::
  
  cd /lustre/work/mhoyosro/software/


2) Donwload from: https://github.com/MesserLab/SLiM.git
-------------------------------------------------------

.. code-block::
  
  cd SLiM-master
  mkdir build
  cd build
  make ..

3) Set the path:
----------------

.. code-block::

  export PATH=/lustre/work/mhoyosro/software/SLiM-master/build/:${PATH}
