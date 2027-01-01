# https://github.com/crux-toolkit/crux-toolkit/issues/755
# Evidence: without .git/HEAD, CRUX_VERSION has no date, and
# getDateFromCurxVersion() throws std::out_of_range on it.
# This needs no second Crux build: it runs the two pieces involved.
repo="$(cd "$ISSUE_DIR/../../.." && pwd)"

# 1. The version header for a git worktree (.git is a file) and a tarball
#    (no .git), next to a normal clone.
for layout in clone worktree tarball; do
  src="$PWD/src-$layout"; mkdir -p "$src"
  case $layout in
    clone)    git -C "$src" init -q &&
              git -C "$src" -c user.name=t -c user.email=t@t \
                commit -q --allow-empty -m x ;;
    worktree) echo "gitdir: /elsewhere/.git/worktrees/x" > "$src/.git" ;;
    tarball)  ;;
  esac
  (cd "$src" && cmake -DSOURCE_DIR="$src" -DCRUX_VERSION=5.0.0 \
     -P "$repo/make-version-header.cmake" > /dev/null &&
   echo "$layout: $(cat crux_version.h)")
done

# 2. getDateFromCurxVersion() as it is in src/util/crux-utils.cpp,
#    compiled against those two kinds of version string.
func="$(sed -n '/^std::string getDateFromCurxVersion(){/,/^}/p' \
        "$repo/src/util/crux-utils.cpp")"
for v in 5.0.0-0f57aa5-2026-09-29 5.0.0; do
  printf '#include <iostream>\n#include <string>\n%s\n%s\n' "$func" \
    'int main(){try{std::string d=getDateFromCurxVersion();std::cout<<"date=\""<<d<<"\"\n";}
     catch(std::exception& e){std::cout<<"exception: "<<e.what()<<"\n";return 1;}}' \
    > date.cpp
  g++ -DCRUX_VERSION="\"$v\"" -o date date.cpp && echo "CRUX_VERSION=$v: $(./date)"
done
