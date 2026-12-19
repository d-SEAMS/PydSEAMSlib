{
  description = "pydseams: Python bindings for the d-SEAMS C++ engine";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
    nixpkgsIntelDarwin.url = "github:NixOS/nixpkgs/nixpkgs-26.05-darwin";
    # Source only: meson builds seams-core as a subproject. Use the same revision as
    # subprojects/seams-core.wrap.
    seams-core = {
      url = "github:d-SEAMS/seams-core/a94e04b3bf999d335b1a77d50985bfb97eb6b9be";
      flake = false;
    };
  };

  outputs =
    { self, nixpkgs, nixpkgsIntelDarwin, seams-core }:
    let
      inherit (nixpkgs) lib;
      systems = [
        "x86_64-linux"
        "aarch64-linux"
        "x86_64-darwin"
        "aarch64-darwin"
      ];
      forAllSystems = lib.genAttrs systems;
      pkgsFor =
        system:
        if system == "x86_64-darwin" then
          nixpkgsIntelDarwin.legacyPackages.${system}
        else
          nixpkgs.legacyPackages.${system};
    in
    {
      packages = forAllSystems (
        system:
        let
          pkgs = pkgsFor system;
          # Rust 1.95 and LLVM 21 agree on the x86 VNNI intrinsic in rgsafemath.
          rustTools =
            if system == "x86_64-linux" then
              nixpkgsIntelDarwin.legacyPackages.${system}.rustPackages_1_95
            else
              pkgs;
          pydseams = pkgs.callPackage ./nix/package.nix {
            inherit (rustTools) cargo rustc;
            python3 = pkgs.python312;
            seams-core-src = seams-core;
          };
        in
        {
          inherit pydseams;
          default = pydseams;
        }
      );

      checks = forAllSystems (system: {
        pydseams = self.packages.${system}.default;
        default = self.checks.${system}.pydseams;
      });

      devShells = forAllSystems (
        system:
        let
          pkgs = pkgsFor system;
        in
        {
          default = pkgs.mkShell {
            name = "pydseams-dev";
            inputsFrom = [ self.packages.${system}.default ];
            packages = with pkgs.python312.pkgs; [
              pytest
              hypothesis
            ];
          };
        }
      );

      formatter = forAllSystems (system: (pkgsFor system).nixfmt);
    };
}
